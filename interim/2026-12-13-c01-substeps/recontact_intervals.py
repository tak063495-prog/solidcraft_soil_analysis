"""Resolve changes in post-recontact work products by load interval."""

import argparse
import json
from fractions import Fraction
from itertools import pairwise
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from dissipation_origin import GRID, POINTS, STAGES
from recontact_carry import ORIGINAL, TRIAL, decompose_history, load_values
from recontact_mid import OUT as DIAGNOSIS
from recontact_mid import SOURCE as MIDDLE
from recontact_mid import validate as validate_mid
from recontact_windows import INDEX, PHASES, score, status_groups
from recontact_windows import OUT as WINDOWS
from uniform import HERE, LEVELS, read, require, save, sha

OUT = HERE / "recontact-intervals.json"
CARRY = HERE / "recontact-carry.json"
START = INDEX * GRID
LATER = STAGES[INDEX + 1 :]


def products(changes, weights, observed):
    """Each increment persists up to the end of the observed interval.

    weights include the two endpoints of the comparison, without division by 2.
    The inclusive suffix includes the current increment exactly once.
    """
    require(
        changes.dtype == weights.dtype == object
        and changes.ndim == 3
        and weights.ndim == 3
        and weights.shape[1] > 0
        and changes.shape[0] == 2
        and weights.shape[0] == 2
        and weights.shape[2:] == changes.shape[2:]
        and observed >= 0
        and changes.shape[1] == observed + weights.shape[1],
        "invalid signed increments",
    )
    sums = np.cumsum(weights[:, ::-1], axis=1)[:, ::-1]
    early = changes[:, :observed] * sums[:, :1]
    within = changes[:, observed:] * sums
    return np.concatenate([early, within], axis=1)


def scaled_dot(carry, name, power):
    shift = power - carry["denominator_power_of_two"]
    require(shift >= 0, "inconsistent work denominator")
    return int(carry["stages"][name]["dot_numerator"]) << shift


def interval_partition(values, groups, before, after):
    """Split B1*C1 - B0*C0 symmetrically into the two level-pair changes."""
    require(
        values.shape == (2, 3, GRID * len(STAGES), POINTS)
        and np.array_equal(values[0, :, :START], values[1, :, :START])
        and np.all(values >= 0)
        and np.all(values[:, :, 1:] >= values[:, :, :-1]),
        "changed opening or decreasing work",
    )
    require(
        tuple(groups) == PHASES
        and all(v.dtype == bool and v.shape == (GRID,) for v in groups.values())
        and np.all(np.sum(list(groups.values()), axis=0) == 1),
        "overlapping or missing contact windows",
    )
    exact, unit = dyadic(values)
    power = 2 * (unit.bit_length() - 1) + 1
    base, trial = np.diff(exact, axis=1)
    changes = np.diff((trial - base)[:, START - 1 :], axis=1)
    stages = {}
    for idx, name in enumerate(LATER, 1):
        start = START + idx * GRID
        stop = start + GRID
        b, t = base[:, start:stop], trial[:, start:stop]
        per_point = products(changes[:, : stop - START], (b + t)[::-1], idx * GRID)
        # Check all 32 point identities independently before summing over points.
        initial = 2 * (b[0] * b[1]).sum(axis=0)
        final = 2 * (t[0] * t[1]).sum(axis=0)
        require(
            np.array_equal(per_point.sum(axis=(0, 1)), final - initial)
            and sum(initial) == scaled_dot(before, name, power)
            and sum(final) == scaled_dot(after, name, power),
            "unbalanced work change",
        )
        rows = per_point.sum(axis=2)
        early = rows[:, :GRID]
        parts = {k: early[:, mask].sum(axis=1) for k, mask in groups.items()}
        for j, stage in enumerate(LATER[:idx], 1):
            parts[stage] = rows[:, j * GRID : (j + 1) * GRID].sum(axis=1)
        require(
            sum(map(sum, parts.values())) == sum(final) - sum(initial),
            "incomplete interval sum",
        )
        stages[name] = {
            "before": str(sum(initial)),
            "after": str(sum(final)),
            "parts": {k: list(map(str, v)) for k, v in parts.items()},
            "recontact_nonzero": {
                str(i + 1): list(map(str, v)) for i, v in enumerate(early.T) if any(v)
            },
        }
    return {"denominator_power_of_two": power, "stages": stages}


def statuses(root, report):
    frames = []
    for n in LEVELS:
        path = root / str(n) / "fields/contact_status.bin"
        record = report["levels"][str(n)]["fields"]["fields"]["contact_status"]
        require(
            record["shape"] == [POINTS]
            and record["dtype"] == "|u1"
            and record["sha256"] == sha(path),
            "different contact status",
        )
        history = np.fromfile(path, dtype=np.uint8).reshape(len(STAGES) * GRID, POINTS)
        frames.append(history[START : START + GRID])
    return np.stack(frames)


def repeated_tail(positions, n):
    """Require sampled endpoints, preserving the order of all accepted step sizes."""
    groups = []
    current = []
    previous = Fraction(0)
    for t in positions:
        end = Fraction(t)
        require(
            previous < end <= Fraction(len(groups) + 1, GRID), "skipped grid boundary"
        )
        current.append(n * (end - previous))
        previous = end
        if end * GRID == len(groups) + 1:
            groups.append(current)
            current = []
    require(len(groups) == GRID and not current, "incomplete recontact grid")
    first = GRID
    while first > 1 and groups[first - 2] == groups[-1]:
        first -= 1
    widths = [float(v) for v in groups[-1]]
    require(
        all(v == f for v, f in zip(groups[-1], widths, strict=True)), "lost precision"
    )
    return {"first_interval": first, "widths_times_N": widths}


def after_closure(positions, n, first_closed):
    start = first_closed / GRID
    require(positions.count(start) == 1, "missing first closed endpoint")
    tail = positions[positions.index(start) :]
    widths = [n * (Fraction(b) - Fraction(a)) for a, b in pairwise(tail)]
    require(
        tail[-1] == 1 and all(0 < v <= 1 for v in widths), "invalid accepted increment"
    )
    return {
        "steps": len(widths),
        "over_half_base": sum(v > Fraction(1, 2) for v in widths),
    }


def accepted_steps(folder, report, first_closed):
    profiles = {}
    for n in LEVELS:
        path = folder / str(n)
        level = report["levels"][str(n)]
        record = level["receipt"]
        require(
            all(
                sha(path / name) == record[name]
                for name in ("input.json", "dissipation.jsonl")
            ),
            "unverified step history",
        )
        rule = read(path / "input.json")["settings"]["boundary_refinements"][
            "recontact"
        ]
        require(rule["weight_closed_slip"] is True, "different recontact control")
        with (path / "dissipation.jsonl").open("rb") as source:
            positions = [t for stage, t, _ in map(json.loads, source) if stage == INDEX]
        stage = level["stages"][INDEX]
        require(
            stage["stage"] == "recontact" and len(positions) == stage["accepted"],
            "inconsistent accepted steps",
        )
        profiles[str(n)] = {
            "accepted": len(positions),
            "after_first_closed_endpoint": after_closure(positions, n, first_closed),
            "minimum_contact_substeps": rule["minimum_contact_substeps"],
            **repeated_tail(positions, n),
        }
    return profiles


def measure(original, middle, doubled):
    sources = (ORIGINAL, MIDDLE, TRIAL, DIAGNOSIS, CARRY, WINDOWS)
    digests = {p.name: sha(p) for p in sources}
    baseline = read(ORIGINAL)
    old = read(CARRY)
    mid = read(DIAGNOSIS)
    validate_mid(mid)
    base = load_values(original, baseline)
    status = statuses(original, baseline)
    require(
        old["baseline"] == mid["carry"]["baseline"] == decompose_history(base, baseline)
        and score(baseline)["passed"]
        and baseline["opening"] == 0.75,
        "different original history",
    )
    cases = {}
    closed = np.all(status[-1] != 0, axis=1)
    require(
        np.any(closed) and not np.any(closed[:-1] & ~closed[1:]),
        "expected sustained recontact",
    )
    first_closed = int(np.argmax(closed)) + 1
    steps = {"baseline": accepted_steps(original, baseline, first_closed)}
    for label, path, folder, key, carry, windows in (
        ("middle", MIDDLE, middle, "recontact_75_mid", mid["carry"], mid["windows"]),
        ("doubled", TRIAL, doubled, "recontact_75", old, read(WINDOWS)["full"]),
    ):
        source = read(path)
        trial = source[key]
        require(
            digests[path.name]
            == carry["trial_sha256"]
            == windows["trial_source_sha256"]
            and digests[ORIGINAL.name]
            == source["reference"]
            == carry["baseline_sha256"]
            == windows["original_sha256"]
            and trial["opening"] == baseline["opening"]
            and score(trial) == windows["trial"]
            and score(baseline) == windows["baseline"],
            "wrong study",
        )
        data = load_values(folder, trial)
        masks, contact = status_groups(np.stack([status, statuses(folder, trial)]))
        require(
            contact == windows["contact"]
            and not np.any(contact["different_from_reference"])
            and decompose_history(data, trial) == carry["trial"],
            "different classification or work",
        )
        cases[label] = interval_partition(
            np.stack([base, data]), masks, old["baseline"], carry["trial"]
        )
        steps[label] = accepted_steps(folder, trial, first_closed)
    common = max(
        row["first_interval"] for run in steps.values() for row in run.values()
    )
    require(np.all(status[:, common - 1 :] != 0), "tail includes open points")
    require(all(sha(p) == digests[p.name] for p in sources), "changed inputs")
    return {
        "source_sha256": digests,
        "level_pairs": [[256, 512], [512, 1024]],
        "last_repeating_from": common,
        "first_closed_endpoint": first_closed,
        "accepted_profiles": steps,
        "end_open_points": np.count_nonzero(status[-1] == 0, axis=1).tolist(),
        "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "middle", "doubled"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = measure(args.original, args.middle, args.doubled)
    if args.check:
        require(read(args.output) == report, "different interval contributions")
    else:
        save(args.output, report)
    for label, run in report["cases"].items():
        unit = 1e12 / 2 ** run["denominator_power_of_two"]
        for name, row in run["stages"].items():
            print(
                label,
                name,
                {k: round(sum(map(int, v)) * unit, 2) for k, v in row["parts"].items()},
            )
