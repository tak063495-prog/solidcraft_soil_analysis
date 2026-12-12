"""Check the complete diagnostic against archived live progress and source hashes."""

import argparse
import json
import os
from pathlib import Path

from compare import canonical, check, events, load, require
from experiment import replay, sources
from parent_probe import FOLDER, PLAN, REFERENCE, controls, expected
from screen import PLAN as OPTIONS

PARENT_HASH = "672c92de0afbc1f14f58c58f9baf08928bb02914b8007b8cf950430f3fa0c223"


def live():
    job, record = controls()
    entries = events(FOLDER / "original.jsonl")
    require(
        len(entries) == 20
        and all(
            row["job_id"] == job["job_id"]
            and row["schema"] == "soil-fem-stages-job-progress/1"
            and row["sequence"] == seq
            for seq, row in enumerate(entries, 585)
        ),
        "wrong live sequence",
    )
    parent = entries[0]["progress"]
    require(
        parent["kind"] == "accepted" and parent["progress"] == 0.4755859375,
        "wrong saved point",
    )
    return record, [row["progress"] for row in entries[1:]]


def untimed(rows):
    result = json.loads(canonical(rows))
    for event in result:
        if event["linear_solve"] is not None:
            require(event["linear_solve"]["elapsed_seconds"] > 0, "invalid time")
            del event["linear_solve"]["elapsed_seconds"]
    return result


def compare_trials(build, traces):
    record, history = live()
    require(
        build["files"] == expected()
        and build["plan"] == PLAN
        and build["parent"] == replay.sha(REFERENCE),
        "different diagnostic build",
    )
    reference = traces["ilu0"]
    require(
        canonical(untimed(reference[1:-1])) == canonical(untimed(history)),
        "control differs from live run",
    )
    parent = reference[0]["parent"]
    require(parent == PARENT_HASH, "invalid parent")
    control = {
        "kind": "source",
        "mode": "h9",
        "result": record["checkpoint_sha256"],
        "parent": parent,
        "settings": load(FOLDER / "case.json")["settings"],
        "held_out": {"progress_from": 0.4755859375, "progress_to": 0.4765625},
    }
    summary = {}
    for key in PLAN:
        kind = "ilu0" if key == "ilu0" else "ilut"
        row = check(
            traces[key],
            kind,
            build["binary"],
            ilut=OPTIONS[key],
            baseline=[control, *history],
        )
        summary[key] = {
            "ilut": OPTIONS[key],
            "reason": traces[key][-1]["reason"],
            **row,
        }
    require(
        summary["ilu0"]["accepted"] and summary["ilu0"]["newton"] == 8,
        "expected accepted live control",
    )
    return {
        "generation": record["generation"],
        "checkpoint_sha256": record["checkpoint_sha256"],
        "original_trace_sha256": replay.sha(FOLDER / "original.jsonl"),
        "matched_control_events": len(history),
        "runs": summary,
    }


def summarize(path):
    build = load(path / "build.json")
    traces = {k: events(path / (k + ".jsonl")) for k in PLAN}
    result = compare_trials(build, traces)
    result["build_sha256"] = replay.sha(path / "build.json")
    for key in PLAN:
        result["runs"][key]["log_sha256"] = replay.sha(path / (key + ".jsonl"))
    return result


def retain(path, out):
    build = load(path / "build.json")
    exe = (
        path
        / "target/release/examples"
        / ("replay.exe" if os.name == "nt" else "replay")
    )
    require(
        replay.sha(exe) == build["binary"] and sources(path) == build["files"],
        "changed executable or sources",
    )
    report = summarize(path)
    out.mkdir(parents=True)
    for name in ["build.json", *(k + ".jsonl" for k in PLAN)]:
        (out / name).write_bytes((path / name).read_bytes())
    require(summarize(out) == report, "different copy")
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    print(json.dumps(retain(args.path, args.out), indent=2))
