"""Check each restart length against the last accepted state and the failed step."""

import argparse
import json
import shutil
from pathlib import Path

from compare import canonical, check, events, load, require
from parent_audit import FOLDER, untimed
from parent_probe import controls
from restart_study import (
    FILES,
    GOAL,
    PLAN,
    REASON,
    SLOT,
    START,
    manifest,
    replay,
    validate,
)

LAST_ROWS = "56076eaa0fb733dc5b4e3bf8161d5cb2a1abb4b16139873d10ca8bea2495c450"


def verify_terminal(path):
    for name in ("status.json", "recovery.json"):
        require(replay.sha(path / name) == FILES[name], "different " + name)
    job, _ = controls()
    rec = load(path / "recovery.json")
    status = load(path / "status.json")
    require(replay.sha(path / "last.jsonl") == LAST_ROWS, "different last attempt")
    rows = events(path / "last.jsonl")
    require(
        rec["generation"] == 66
        and rec["checkpoint"] == SLOT
        and rec["checkpoint_sha256"] == FILES[SLOT]
        and status["state"] == "failed"
        and status["artifact_sha256"] == FILES["incomplete.json"]
        and status["job_id"] == job["job_id"] == rec["job_id"]
        and status["progress_events"] == 10946
        and len(rows) == 6
        and all(
            row["job_id"] == job["job_id"]
            and row["schema"] == "soil-fem-stages-job-progress/1"
            and row["sequence"] == i
            for i, row in enumerate(rows, 10941)
        ),
        "different job, recovery slot or progress sequence",
    )
    first, *trial = [row["progress"] for row in rows]
    require(
        first["progress"] == START
        and first["kind"] == "accepted"
        and first["relative_force_residual"] <= 1e-8
        and trial[0]["kind"] == "attempt_started"
        and all(r["progress"] == GOAL for r in trial)
        and trial[-1] == status["last_progress"]
        and trial[-1]["kind"] == "rejected"
        and trial[-1]["reason"] == REASON,
        "not the failed minimum increment",
    )
    return trial


def compare(build, reference, traces):
    require(build["files"] == manifest(), "changed implementation")
    require(list(traces) == list(PLAN[: len(traces)]) and traces, "missing reference")
    require(
        canonical(untimed(traces["r60"][1:-1])) == canonical(untimed(reference)),
        "different control history",
    )
    parent = traces["r60"][0]["parent"]
    require(
        parent == "956bf83e200cd840875caa94c6ad480febb1553f0603d26874b204d279265154",
        "different committed state",
    )
    results = {}
    for key, rows in traces.items():
        restart = int(key[1:])
        settings = load(FOLDER / "case.json")["settings"]
        settings["linear_solver"]["options"]["restart"] = restart
        source = {
            "kind": "source",
            "mode": "h9",
            "result": FILES[SLOT],
            "parent": parent,
            "held_out": {"progress_from": START, "progress_to": GOAL},
            "settings": settings,
        }
        result = check(rows, "ilu0", build["binary"], baseline=[source, *reference])
        solves = [r["linear_solve"] for r in rows[1:-1] if r["kind"] == "linear_solved"]
        for item in solves:
            require(
                item["restarts"] == (item["iterations"] - 1) // restart
                and item["matrix_storage_bytes"] == 14100232,
                "inconsistent GMRES counters",
            )
        results[key] = {
            "restart": restart,
            "reason": rows[-1]["reason"],
            "iterations_per_completed_solve": [v["iterations"] for v in solves],
            **result,
        }
    return results


def verify(path, modes=PLAN):
    build = load(path / "build.json")
    trial = verify_terminal(path)
    traces = {key: events(path / (key + ".jsonl")) for key in modes}
    results = compare(build, trial, traces)
    return {
        "generation": 66,
        "start": START,
        "target": GOAL,
        "original_job": FILES,
        "build_sha256": replay.sha(path / "build.json"),
        "trace_sha256": {key: replay.sha(path / (key + ".jsonl")) for key in modes},
        "untimed_match": len(trial),
        "runs": results,
    }


def retain(work, output):
    validate(work)
    require(not output.exists(), "new evidence directory required")
    output.mkdir(parents=True)
    for name in (
        "recovery.json",
        "status.json",
        "build.json",
        *(k + ".jsonl" for k in PLAN),
    ):
        shutil.copyfile(work / name, output / name)
    lines = (work / "progress.jsonl").read_bytes().splitlines(keepends=True)
    (output / "last.jsonl").write_bytes(b"".join(lines[-6:]))
    report = verify(output)
    with (output / "summary.json").open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--retain", type=Path)
    args = parser.parse_args()
    if args.retain:
        retain(args.retain.resolve(), args.evidence)
    report = verify(args.evidence)
    require(report == load(args.evidence / "summary.json"), "different saved results")
    for key, entry in report["runs"].items():
        print(key, entry["accepted"], entry["gmres_iterations"], entry["final_force"])
