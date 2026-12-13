"""Bind the secant estimates to accepted states and verify all terminal components."""

import argparse
import json
import re
import shutil
from pathlib import Path

from compare import events, load, require
from parent_audit import untimed
from parent_probe import FOLDER
from secant import ORIGINS, manifest, references, replay, validate
from span_audit import attempts, history
from span_fields import fields


def live(label, *, refs=references, origins=ORIGINS):
    a, _, p = refs(label)
    job = load(a)["job_id"]
    rows = events(p)
    _, start, seq = origins[label]
    require(
        rows
        and all(
            row["sequence"] == seq + i and row["job_id"] == job
            for i, row in enumerate(rows)
        ),
        "unbound live ledger",
    )
    first, *trials = [row["progress"] for row in rows]
    require(
        first["kind"] == "accepted" and first["progress"] == start,
        "different first state",
    )
    control = history(trials, "ilu0", begin=start)
    require(
        control["accepted"] == len(control["attempts"]) == 8
        and all(t["to"] - t["from"] == 1 / 1024 for t in control["attempts"]),
        "different baseline increments",
    )
    return trials, control


def check_seeds(log, begin):
    start = begin
    previous = None
    size = 1 / 1024
    trial = None
    waiting = False
    result = []
    seeds = 0
    for row in log:
        kind = row["kind"]
        if kind == "attempt_started":
            require(
                trial is None and row["progress"] == start + size and size >= 1 / 4096,
                "unexpected increment",
            )
            trial = row["progress"]
            waiting = True
        elif kind == "predictor":
            require(
                waiting
                and row
                == {
                    "kind": "predictor",
                    "start": start,
                    "goal": trial,
                    "previous": previous,
                    "enabled": previous is not None,
                },
                "predictor not from accepted pair",
            )
            seeds += int(previous is not None)
            waiting = False
            continue
        else:
            require(not waiting and trial is not None, "missing predictor")
            if kind in ("accepted", "rejected"):
                if kind == "accepted":
                    previous, start = start, trial
                else:
                    size /= 2
                trial = None
        result.append(row)
    require(trial is None and not waiting, "incomplete attempt")
    return result, seeds


def measure(label, data, build):
    a, b, raw = references(label)
    control, baseline = live(label)
    source, *log, ending = data
    require(
        build["files"] == manifest()
        and source["kind"] == "source"
        and source["mode"] == label
        and source["result"] == load(a)["checkpoint_sha256"]
        and source["binary"] == build["binary"]
        and source["settings"] == load(FOLDER / "case.json")["settings"],
        "different solver or start",
    )
    start = ORIGINS[label][1]
    rows, count = check_seeds(log, start)
    return compare_span(
        label, source, rows, ending, count, start, b, raw, control, baseline
    )


def compare_span(label, source, rows, ending, count, start, b, raw, control, baseline):
    candidate = history(rows, "ilu0", begin=start)
    first = next(attempts(rows))
    require(untimed(first) == untimed(next(attempts(control))), "initial trial changed")
    require(
        ending["kind"] == "span_outcome"
        and ending["target_sha256"] == load(b)["checkpoint_sha256"]
        and ending["progress"] == candidate["progress"]
        and ending["accepted"] == candidate["accepted"]
        and ending["attempts"] == len(candidate["attempts"])
        and ending["matched"] is (candidate["progress"] == baseline["progress"])
        and all(
            re.fullmatch("[0-9a-f]{64}", k)
            for k in (source["parent"], ending["state"], ending["control"])
        ),
        "different outcome",
    )
    if ending["matched"]:
        require(
            candidate["accepted"] == 8
            and count == 7
            and ending["reason"] == "checkpoint_requested",
            "invalid endpoint",
        )
    first_forces = [
        [group[1]["relative_force_residual"] for group in attempts(path)]
        for path in (control, rows)
    ]
    return {
        "case": label,
        "live_sha256": replay.sha(raw),
        "solver_sha256": source["binary"],
        "parent_state_sha256": source["parent"],
        "seeds": count,
        "first_forces": first_forces,
        "baseline": baseline,
        "candidate": candidate,
        "outcome": ending,
        "full_gravity_relative_error": None,
    }


def audit(work, label, output, check, *, verify=validate, analyze=measure):
    build = verify(work, label)
    folder = work / label
    trace = folder / "trial.jsonl"
    data = analyze(label, events(trace), build)
    end = data["outcome"]
    if end["matched"]:
        data["comparison"] = fields(folder, end, end=data["baseline"]["progress"])
    if check:
        require(
            load(output / "summary.json") == data
            and load(output / "build.json") == build
            and replay.sha(trace) == replay.sha(output / "trial.jsonl"),
            "changed evidence",
        )
    else:
        output.mkdir(parents=True)
        for p in (trace, work / "build.json"):
            shutil.copyfile(p, output / p.name)
        with (output / "summary.json").open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    print(
        label,
        end["matched"],
        data["candidate"]["corrections"],
        data["candidate"]["completed_gmres_iterations"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("label", choices=ORIGINS)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.work.resolve(), args.label, args.output, args.check)
