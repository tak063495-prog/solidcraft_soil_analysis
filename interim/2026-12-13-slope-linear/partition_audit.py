"""Check the material cap, actual line search and matched 4069/4096 prefix."""

import argparse
import gzip
import json
import math
import re
from pathlib import Path

import late_switch
import partition_limit
import partition_search
import secant_weight
from column_audit import review_attempts
from compare import canonical, events, load, require
from experiment import HERE, replay
from late_switch_audit import PARENT, START, TARGET, attempt, fields
from recheck_audit import write
from retain_audit import normalized
from wider_audit import configuration

REFERENCE = "3765de45775e3b47ef4a17706647582568b652861c5266779b3aa8b51f281f6d"
POINTS = 129600


def baseline():
    path = HERE / "column-evidence/trial.jsonl.gz"
    require(replay.sha(path) == REFERENCE, "different minimum-step comparison")
    with gzip.open(path) as f:
        return [e for e in map(json.loads, f) if e.get("progress") == TARGET]


def close(a, b):
    return math.isclose(a, b, rel_tol=2e-14, abs_tol=0)


def valid_count(x, low, high):
    return type(x) is int and low <= x <= high


def summarize_direction(rows, current, following, *, shorter=False):
    direction, *rest = rows
    iteration = current["newton_iteration"]
    start = current["relative_force_residual"]
    require(
        direction["event"] == "direction"
        and all(e["iteration"] == iteration for e in rows)
        and start == direction["before"]
        and math.isfinite(start)
        and start > 1e-8
        and 0 < direction["max_abs"] <= direction["norm"] < math.inf
        and direction["norm"] <= math.sqrt(19320) * direction["max_abs"]
        and valid_count(direction["current_max"], 1, direction["allocated_max"])
        and current["maximum_material_partitions"] == direction["allocated_max"]
        and POINTS <= direction["current_sum"] <= direction["allocated_sum"]
        and direction["allocated_sum"] <= POINTS * direction["allocated_max"],
        "invalid Newton direction",
    )
    sequence = iter(rest)
    count = 0
    capped = 0
    maximum = 0
    trials = 0
    extra = 0
    accepted = None
    verdict = None
    outgoing = direction["allocated_sum"]
    new_max = direction["allocated_max"]
    expected = None
    for p in sequence:
        require(
            verdict is None
            and p["event"] == "proposal"
            and count < 16
            and p["alpha"] == 2.0**-count
            and valid_count(p["peak"], 0, POINTS - 1)
            and valid_count(p["maximum"], 1, 500000000)
            and valid_count(p["current_at_peak"], 1, direction["current_max"])
            and valid_count(p["limited"], 0, POINTS)
            and valid_count(p["changed"], 0, POINTS)
            and POINTS + p["maximum"] - 1 <= p["needed_sum"] <= POINTS * p["maximum"],
            "invalid backtracking sequence",
        )
        count += 1
        maximum = max(maximum, p["maximum"])
        alpha = p["alpha"]
        if p["limited"]:
            require(p["maximum"] > 4, "cap below four")
            capped += 1
            continue
        require(p["maximum"] <= max(4, 2 * p["current_at_peak"]), "unbounded peak")
        row = next(sequence, None)
        require(
            row and row["alpha"] == alpha and type(row["take"]) is bool,
            "missing evaluation",
        )
        trial_value = row["trial"]
        require(
            trial_value is None or 0 <= trial_value < math.inf, "invalid trial residual"
        )
        if p["changed"]:
            require(
                row["event"] == "restart"
                and 1e-8 < row["refreshed"] < math.inf
                and row["new_sum"] > outgoing
                and row["new_max"] >= new_max,
                "invalid refreshed partition",
            )
            outgoing = row["new_sum"]
            new_max = row["new_max"]
            reference = min(start, row["refreshed"])
            verdict = "step" if row["take"] else "retain"
            expected = trial_value if row["take"] else row["refreshed"]
        else:
            require(
                row["event"] == "search" and trial_value is not None,
                "missing ordinary search",
            )
            reference = start
            if row["take"]:
                verdict = "advance"
                expected = trial_value
        trials += 1
        require(
            row["take"]
            == (
                trial_value is not None
                and trial_value < reference * (1.0 - 1e-4 * alpha)
            ),
            "different decrease decision",
        )
        if row["take"]:
            accepted = alpha
        elif shorter and verdict == "retain":
            while count < 16:
                step = next(sequence, None)
                alpha *= 0.5
                count += 1
                extra += 1
                require(
                    step
                    and step["event"] == "shorter"
                    and step["alpha"] == alpha
                    and type(step["take"]) is bool
                    and type(step["covered"]) is bool
                    and POINTS + step["maximum"] - 1
                    <= step["needed_sum"]
                    <= POINTS * step["maximum"],
                    "invalid shorter sequence",
                )
                value = step["trial"]
                require(
                    (value is None or (step["covered"] and 0 <= value < math.inf))
                    and (
                        not step["covered"]
                        or (
                            step["maximum"] <= new_max
                            and step["needed_sum"] <= outgoing
                        )
                    )
                    and step["take"]
                    == (value is not None and value < reference * (1.0 - 1e-4 * alpha)),
                    "invalid shortened correction",
                )
                trials += int(step["covered"])
                if step["take"]:
                    accepted = alpha
                    verdict = "step"
                    expected = value
                    break
    if verdict is None:
        require(count == 16 and following is None, "incomplete line search")
        verdict = "exhausted"
    else:
        reason = None if verdict == "advance" else "material_repartition_" + verdict
        require(
            following is not None
            and following["newton_iteration"] == iteration + 1
            and following["reason"] == reason
            and following["maximum_material_partitions"] == new_max
            and close(expected, following["relative_force_residual"]),
            "different next Newton state",
        )
    return {
        "iteration": iteration,
        "residual": start,
        "norm_m": direction["norm"],
        "current": direction["current_max"],
        "allocated": direction["allocated_max"],
        "outgoing_sum": outgoing,
        "maximum_proposal": maximum,
        "capped": capped,
        "evaluated": trials,
        "extra_candidates": extra,
        "verdict": verdict,
        "alpha": accepted,
        "taken_norm_m": (accepted or 0.0) * direction["norm"],
        "after": expected,
    }


def initial_screen(screen, reference):
    rows = screen["samples"]
    require(
        [r["eighths"] for r in rows] == list(range(8, -1, -1))
        and rows[0]["force"] == reference["relative_force_residual"]
        and rows[0]["maximum"]
        == rows[0]["allocated"]
        == reference["maximum_material_partitions"]
        and rows[0]["sum"] == rows[0]["allocated_sum"]
        and rows[-1]["norm_m"] == 0
        and rows[0]["norm_m"] > 0,
        "wrong predictor endpoints",
    )
    for row in rows:
        require(
            0 <= row["force"] < math.inf
            and row["allocated"] == rows[0]["allocated"]
            and row["allocated_sum"] == rows[0]["allocated_sum"]
            and valid_count(row["maximum"], 1, row["allocated"])
            and POINTS + row["maximum"] - 1 <= row["sum"] <= row["allocated_sum"]
            and math.isclose(
                row["norm_m"],
                rows[0]["norm_m"] * row["eighths"] / 8,
                rel_tol=1e-11,
                abs_tol=1e-14,
            ),
            "invalid predictor displacement or material history",
        )
    best = min(rows, key=lambda row: row["force"])
    require(
        best["force"] == screen["minimum"] and best["eighths"] == screen["winner"],
        "wrong predictor selection",
    )
    return best


def directions(body, proposals, *, shorter=False, screen=None):
    states = [r for r in body if r["kind"] == "newton"]
    linear = [r for r in body if r["kind"] == "linear_solved"]
    require(
        len(states) in (len(linear), len(linear) + 1) and states, "incomplete trial"
    )
    groups = []
    for item in proposals:
        if item["event"] == "direction":
            groups.append([])
        require(groups, "proposal before direction")
        groups[-1].append(item)
    require(len(groups) == len(linear), "missing direction")
    summary = []
    for i, rows in enumerate(groups):
        require(
            linear[i]["newton_iteration"] == states[i]["newton_iteration"] == i,
            "wrong iteration",
        )
        if summary:
            require(
                summary[-1]["outgoing_sum"] == rows[0]["allocated_sum"],
                "allocation gap",
            )
        summary.append(
            summarize_direction(
                rows,
                states[i],
                states[i + 1] if i + 1 < len(states) else None,
                shorter=shorter,
            )
        )
    first = next((x["iteration"] for x in summary if x["capped"]), None)
    extra = next((x["iteration"] for x in summary if x["extra_candidates"]), None)
    change = min((i for i in (first, extra) if i is not None), default=None)
    match = len(body) if change is None else 3 + 2 * change
    old = baseline()
    if screen is not None:
        seed = initial_screen(screen, old[1])
        require(
            seed["eighths"] < 8
            and states[0]["relative_force_residual"] == seed["force"]
            and states[0]["maximum_material_partitions"] == seed["allocated"]
            and (
                not groups
                or (
                    groups[0][0]["current_sum"] == seed["sum"]
                    and groups[0][0]["allocated_sum"] == seed["allocated_sum"]
                )
            ),
            "wrong starting iterate",
        )
        match = 1
    require(
        match <= len(old)
        and list(map(normalized, body[:match])) == list(map(normalized, old[:match])),
        "different progress before first limited candidate",
    )
    return {
        "matched_events": match,
        "first_limited_newton": first,
        "first_shortened_newton": extra,
        "corrections": summary,
        "capped": sum(x["capped"] for x in summary),
        "evaluations": sum(x["evaluated"] for x in summary),
        "moved": sum(x["alpha"] is not None for x in summary),
        "min_force": min(x["relative_force_residual"] for x in states),
    }


def audit(job, folder, output, verify, *, shorter=False, weighted=False):
    trial = (
        secant_weight if weighted else partition_search if shorter else partition_limit
    )
    late_switch.validate(job)
    build = trial.check(folder)
    require(load(folder / "build.json") == build, "different build")
    trace = events(folder / (trial.MODE + ".jsonl"))
    source, *body, outcome = trace
    original = load(job / "inputs/case.json")["settings"]
    require(
        canonical(source)
        == canonical(
            {
                "kind": "source",
                "input": late_switch.FAILED,
                "parent": PARENT,
                "mode": trial.MODE,
                "ordering": "natural",
                "settings": configuration(original),
                "binary": build["binary"],
            }
        ),
        "wrong source",
    )
    result, end, solves = attempt(body, TARGET)
    accepted = result["verdict"] == "ok"
    last = body[-1]
    require(
        outcome["kind"] == "outcome"
        and outcome["accepted"] is accepted
        and outcome["reason"] == last["reason"]
        and outcome["newton"] == last["newton_iteration"]
        and outcome["force"] == last["relative_force_residual"]
        and end == outcome["progress"] == (TARGET if accepted else START)
        and re.fullmatch("[0-9a-f]{64}", outcome["state"])
        and (outcome["state"] != PARENT) == accepted
        and result["newton"] <= 35,
        "invalid final state",
    )
    saved = folder / (trial.MODE + "-fields.json")
    if accepted:
        result["fields"] = fields(saved, outcome["state"])
    else:
        require(not saved.exists(), "unexpected saved fields")
    search = folder / "search.jsonl"
    raw = events(search) if search.exists() else []
    screen = load(folder / "seeds.json") if weighted else None
    detail = directions(body, raw, shorter=shorter or weighted, screen=screen)
    if screen is not None:
        detail["screen"] = screen
    log = folder / "probes.csv"
    probes = review_attempts(folder, log.read_bytes(), trace) if log.exists() else []
    expected = {
        f"probe-{e['solve']}-{k}.bin"
        for e in probes
        for k in ("system", "initial", "final")
    }
    require(
        expected == {p.name for p in folder.glob("probe-*.bin")}, "missing probe data"
    )
    result.update(
        detail,
        reference=REFERENCE,
        input=late_switch.FAILED,
        parent=PARENT,
        state=outcome["state"],
        reason=last["reason"],
        solves=len(solves),
        interventions=probes,
    )
    if not verify:
        output.mkdir()
    for name, obj in (("build", build), ("summary", result)):
        write(
            output / (name + ".json"),
            (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    for name, items in (("trial", trace), ("search", raw)):
        write(
            output / (name + ".jsonl.gz"),
            b"".join(canonical(i) + b"\n" for i in items),
            verify,
        )
    if log.exists():
        write(output / "probes.csv", log.read_bytes(), verify)
    print(
        result["verdict"],
        end,
        detail["first_limited_newton"],
        detail["min_force"],
        result["reason"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "folder", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--shorter", action="store_true")
    mode.add_argument("--weighted", action="store_true")
    args = cli.parse_args()
    audit(
        args.job,
        args.folder,
        args.output,
        args.check,
        shorter=args.shorter,
        weighted=args.weighted,
    )
