"""Check the eight-trial trajectory and compare like-for-like terminal fields."""

import argparse
import json
import math
import os
import re
from pathlib import Path

from compare import canonical, events, load, require
from experiment import replay, sources
from parent_audit import untimed
from parent_probe import FOLDER
from span import EVIDENCE, METHOD, TARGET, manifest, records, verify
from span_fields import END, fields

BEGIN = 0.4755859375
MAX_STEPS = 8
SOURCE = FOLDER / "trials" / (METHOD + ".jsonl")


def live():
    origin, _ = records()
    rows = events(EVIDENCE / "live.jsonl")
    require(
        len(rows) == 167
        and all(
            v["job_id"] == origin["job_id"] and v["sequence"] == i
            for i, v in enumerate(rows, 585)
        ),
        "wrong event sequence",
    )
    require(rows[:20] == events(FOLDER / "original.jsonl"), "changed initial reference")
    return [row["progress"] for row in rows[1:]]


def attempts(rows):
    group = []
    for row in rows:
        require(
            row["stage_index"] == 0
            and row["stage"] == "geostatic_equilibration"
            and row["schema"] == "soil-fem-stage-progress/1",
            "different stage",
        )
        require(
            (row["kind"] == "attempt_started") == (len(group) == 0),
            "wrong attempt boundary",
        )
        group.append(row)
        if row["kind"] in ("accepted", "rejected"):
            yield group
            group = []
    require(not group, "unfinished attempt")


def history(rows, kind, *, begin=BEGIN, max_steps=MAX_STEPS, layout=(19320, 861944)):
    groups = list(attempts(rows))
    require(groups, "empty span")
    current = begin
    accepted = 0
    report = []
    for group in groups:
        start, *updates, decision = group
        goal = start["progress"]
        require(
            accepted < max_steps
            and current < goal <= 1
            and all(row["progress"] == goal for row in group),
            "wrong progress",
        )
        require(len(updates) % 2 == 1 and len(updates) <= 71, "incomplete updates")
        forces = []
        solves = []
        for i, row in enumerate(updates):
            require(row["newton_iteration"] == i // 2, "nonsequential Newton updates")
            if i % 2 == 0:
                value = row["relative_force_residual"]
                require(
                    row["kind"] == "newton"
                    and math.isfinite(value)
                    and value >= 0
                    and row["maximum_material_partitions"] > 0,
                    "bad force",
                )
                forces.append(value)
            else:
                info = row["linear_solve"]
                require(
                    row["kind"] == "linear_solved"
                    and info["method"] == "csr_gmres_" + kind
                    and (info["dimension"], info["stored_nonzeros"]) == layout
                    and 0 < info["iterations"] <= 3000
                    and 0 <= info["true_relative_residual"] <= 1e-10
                    and 0 < info["elapsed_seconds"] < math.inf,
                    "bad linear solve",
                )
                solves.append(info)
        require(
            all(r > 1e-8 for r in forces[:-1]), "extra corrections after convergence"
        )
        success = decision["kind"] == "accepted"
        if success:
            require(
                decision["reason"] == "converged_material_force"
                and decision["newton_iteration"] == len(solves)
                and decision["relative_force_residual"] == forces[-1] <= 1e-8,
                "invalid acceptance",
            )
            accepted += 1
        else:
            require(forces[-1] > 1e-8 and decision["reason"], "invalid rejection")
        report.append(
            {
                "from": current,
                "to": goal,
                "accepted": success,
                "reason": decision["reason"],
                "corrections": len(solves),
                "last_force": forces[-1],
                "completed_gmres_iterations": sum(s["iterations"] for s in solves),
                "max_completed_linear_residual": max(
                    (s["true_relative_residual"] for s in solves), default=None
                ),
            }
        )
        if success:
            current = goal
    return {
        "progress": current,
        "accepted": accepted,
        "attempts": report,
        "corrections": sum(a["corrections"] for a in report),
        "completed_gmres_iterations": sum(
            a["completed_gmres_iterations"] for a in report
        ),
    }


def trace_summary(build, rows):
    _, target = records()
    require(
        build["plan"] == [METHOD]
        and build["parent"] == replay.sha(TARGET)
        and build["files"] == manifest(),
        "unverified build",
    )
    source, *body, outcome = rows
    original = events(SOURCE)
    original[0]["binary"] = build["binary"]
    require(canonical(source) == canonical(original[0]), "different parent or method")
    groups = list(attempts(body))
    require(
        groups and canonical(untimed(groups[0])) == canonical(untimed(original[1:-1])),
        "first candidate increment changed",
    )
    reference = history(live(), "ilu0")
    require(
        reference["accepted"] == len(reference["attempts"]) == MAX_STEPS
        and reference["progress"] == END,
        "wrong reference endpoint",
    )
    trial = history(body, "ilut")
    matched = trial["accepted"] == MAX_STEPS and trial["progress"] == END
    require(
        outcome["kind"] == "span_outcome"
        and outcome["target_sha256"] == target["checkpoint_sha256"]
        and outcome["matched"] is matched
        and trial["accepted"] == outcome["accepted"]
        and trial["progress"] == outcome["progress"]
        and len(groups) == outcome["attempts"]
        and all(re.fullmatch("[0-9a-f]{64}", outcome[k]) for k in ("control", "state")),
        "different outcome",
    )
    return {
        "original": reference,
        "candidate": trial,
        "outcome": outcome,
        "same_targets": [a["to"] for a in reference["attempts"]]
        == [a["to"] for a in trial["attempts"]],
        "reference_trace_sha256": replay.sha(EVIDENCE / "live.jsonl"),
        "first_trial_sha256": replay.sha(SOURCE),
    }


def summary(path):
    trace = path / (METHOD + ".jsonl")
    result = trace_summary(load(path / "build.json"), events(trace))
    result.update(
        build_sha256=replay.sha(path / "build.json"),
        candidate_trace_sha256=replay.sha(trace),
    )
    return result


def audit(work):
    data = work / "data"
    verify(data, TARGET)
    exe = (
        work
        / "target/release/examples"
        / ("replay.exe" if os.name == "nt" else "replay")
    )
    build = load(work / "build.json")
    require(
        build["files"] == sources(work) and build["binary"] == replay.sha(exe),
        "changed executable",
    )
    result = summary(work)
    outcome = result["outcome"]
    result["endpoint"] = fields(data, outcome) if outcome["matched"] else None
    return result


def retain(work, out):
    result = audit(work)
    out.mkdir(parents=True)
    for name in ("build.json", METHOD + ".jsonl"):
        (out / name).write_bytes((work / name).read_bytes())
    require(
        summary(out) == {k: v for k, v in result.items() if k != "endpoint"},
        "copy changed",
    )
    (out / "summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    print(retain(args.work, args.out)["outcome"])
