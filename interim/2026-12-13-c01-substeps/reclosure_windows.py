"""Decompose differences between reclosure runs at fixed N by accepted load windows."""

import argparse
import math
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, metric
from boundary_audit import split_trials
from boundary_reaction import dyadic
from current_audit import replay
from fixed_reclosure import (
    LEVELS,
    SOURCES,
    checked_closing,
    controls,
    destination,
    fine_folder,
    read,
    reduced_folder,
    require,
    save,
    sha,
)
from recontact_analysis import decisions

START = STAGES.index("recontact") * GRID
KEYS = ("reaction", "jump", "plastic_dissipation", "plastic_slip")


def windows(targets, count=GRID):
    """Aligned endpoints are mandatory. Never round to a neighbouring sample."""
    groups = []
    k = 0
    previous = 0.0
    for j in range(1, count + 1):
        right = j / count
        first = k
        while k < len(targets) and targets[k] <= right:
            require(previous < targets[k], "non-increasing sequence")
            previous = targets[k]
            k += 1
        require(previous == right and k > first, "missing accepted sample")
        groups.append(tuple(targets[first:k]))
    require(k == len(targets), "extra targets")
    return groups


def breakdown(delta, scale, changed):
    """Re-sum increments separately, preserving the cross term in exact integers."""
    count = len(changed)
    require(
        delta.dtype == object
        and len(delta) == count + 1
        and not np.any(delta[0])
        and changed.dtype == bool
        and changed.shape == (count,),
        "wrong source difference",
    )
    steps = np.diff(delta, axis=0).reshape(count, -1)
    shifted = np.cumsum(np.where(changed[:, None], steps, 0), axis=0)
    full = delta[1:].reshape(count, -1)
    aligned = full - shifted
    require(
        np.array_equal(
            aligned, np.cumsum(np.where(changed[:, None], 0, steps), axis=0)
        ),
        "incorrect accumulated difference",
    )
    s = sum((shifted**2).flat)
    a = sum((aligned**2).flat)
    dot = sum((shifted * aligned).flat)
    squared = sum((full**2).flat)
    require(s + 2 * dot + a == squared, "incorrect cumulative sum")
    return {
        "changed_windows_squared": str(s),
        "same_windows_squared": str(a),
        "dot": str(dot),
        "total_squared": str(squared),
        "changed_norm": math.sqrt(s / scale**2),
        "same_norm": math.sqrt(a / scale**2),
        "total_norm": math.sqrt(squared / scale**2),
        "first_nonzero": next(
            (j for j, row in enumerate(full, 1) if np.any(row)), None
        ),
    }


def measure(cases):
    require([name for name, _, _ in cases] == ["C", "D", "G"], "need C/D/G in order")
    pairs = {}
    masks = {}
    for i, key in enumerate(("C_to_D", "D_to_G")):
        left, right = cases[i][1], cases[i + 1][1]
        different = np.array([a != b for a, b in zip(left, right, strict=True)])
        masks[key] = different
        pairs[key] = {
            "changed_windows": (np.flatnonzero(different) + 1).tolist(),
            "same_windows": int((~different).sum()),
            "fields": {},
        }
    trends = {}
    for field in KEYS:
        samples = np.stack(
            [h.grid(field, GRID)[START - 1 : START + GRID] for _, _, h in cases]
        )
        require(samples.shape[:2] == (3, GRID + 1), "incorrect reclosure grid")
        score = metric(field, *samples[:, 1:])
        trends[field] = score
        values, scale = dyadic(samples)
        for j, (key, mask) in enumerate(masks.items()):
            effect = breakdown(values[j + 1] - values[j], scale, mask)
            require(
                math.isclose(
                    score[("coarse_norm", "fine_norm")[j]],
                    effect["total_norm"],
                    rel_tol=1e-12,
                ),
                "incorrect fixed-N field norm",
            )
            pairs[key]["fields"][field] = {
                "denominator_power_of_two": 2 * (scale.bit_length() - 1),
                **effect,
            }
    return {"local_floor_changes": trends, "pairs": pairs}


def audit(work):
    checked_closing(work)
    results = {}
    for n in LEVELS:
        cases = []
        for name, path in SOURCES.items():
            where = {
                "C": reduced_folder(work, n, True),
                "D": destination(work, n),
                "G": fine_folder(work, n),
            }[name]
            record = read(path)["levels"][str(n)]
            require(
                read(where / "input.json") == controls(n)[name]
                and sha(where / "input.json") == record["input_sha256"],
                "different case",
            )
            trials = split_trials(where, record)["recontact"]
            _, targets = decisions(trials)
            history = replay(where, record)
            cases.append((name, windows(targets), history))
        results[str(n)] = measure(cases)
    return {
        "sources_sha256": {k: sha(path) for k, path in SOURCES.items()},
        "levels": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = audit(args.work.resolve())
    if args.check:
        require(read(args.output) == data, "different window summary")
    else:
        save(args.output, data)
