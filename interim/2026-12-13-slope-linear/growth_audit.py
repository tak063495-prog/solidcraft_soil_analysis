"""Compare cost and field differences only at verified common load endpoints."""

import argparse
import json
import re
from pathlib import Path

from compare import canonical, events, load, require
from experiment import replay
from growth import BEGIN, END, EVIDENCE, PINS, PLAN, manifest, records, verify
from parent_probe import FOLDER
from span_audit import history
from span_fields import fields


def check_schedule(rows, multiple):
    series = history(rows, "ilu0", begin=BEGIN)
    review = series["attempts"]
    count = 8 // multiple
    require(
        len(review) <= count and all(a["accepted"] for a in review[:-1]),
        "extra trial or retry",
    )
    for i, attempt in enumerate(review):
        require(
            attempt["from"] == BEGIN + i * multiple / 1024
            and attempt["to"] == BEGIN + (i + 1) * multiple / 1024,
            "different step",
        )
    require(
        (
            len(review) == count
            and series["accepted"] == count
            and series["progress"] == END
        )
        or not review[-1]["accepted"],
        "unfinished span",
    )
    return series


def control():
    job, *_ = records()
    rows = events(EVIDENCE / "live.jsonl")
    require(
        len(rows) == 146
        and all(
            row["sequence"] == i and row["job_id"] == job["job_id"]
            for i, row in enumerate(rows, 2282)
        ),
        "different live trials",
    )
    reference = check_schedule([v["progress"] for v in rows], 1)
    require(
        (
            reference["accepted"],
            reference["corrections"],
            reference["completed_gmres_iterations"],
        )
        == (8, 61, 34910),
        "reference differs from saved history",
    )
    return reference


def trace(build, key, rows, *, expected_files=manifest, plan=PLAN):
    require(
        key in plan
        and build["files"] == expected_files()
        and build["pins"] == PINS
        and build["plan"] == plan,
        "unverified probe",
    )
    _, _, a, b = records()
    source, *body, outcome = rows
    multiple = int(key[1:])
    require(
        source["kind"] == "source"
        and source["result"] == a["checkpoint_sha256"]
        and source["factor"] == multiple
        and source["binary"] == build["binary"]
        and canonical(source["settings"])
        == canonical(load(FOLDER / "case.json")["settings"])
        and re.fullmatch("[0-9a-f]{64}", source["parent"]),
        "unexpected probe input",
    )
    trial = check_schedule(body, multiple)
    matched = trial["progress"] == END
    require(
        outcome["kind"] == "growth_outcome"
        and outcome["matched"] is matched
        and outcome["progress"] == trial["progress"]
        and outcome["accepted"] == trial["accepted"]
        and outcome["attempts"] == len(trial["attempts"])
        and outcome["target_sha256"] == b["checkpoint_sha256"]
        and all(re.fullmatch("[0-9a-f]{64}", outcome[k]) for k in ("state", "control"))
        and (trial["accepted"] > 0 or outcome["state"] == source["parent"])
        and (
            outcome["reason"] == "checkpoint_requested"
            if matched
            else bool(outcome["reason"])
        ),
        "outcome inconsistent with trace",
    )
    return {"source": source, "trial": trial, "outcome": outcome}


def summary(folder, key):
    f = folder / (key + ".jsonl")
    report = trace(load(folder / "build.json"), key, events(f))
    report.update(
        trace_sha256=replay.sha(f),
        build_sha256=replay.sha(folder / "build.json"),
        control=control(),
    )
    return report


def audit(work, key):
    verify(work)
    report = summary(work, key)
    outcome = report["outcome"]
    folder = work / "data" / key
    require(
        outcome["matched"] == folder.exists(), "unexpected fields for unmatched span"
    )
    report["endpoint"] = (
        fields(folder, outcome, end=END) if outcome["matched"] else None
    )
    return report


def retain(work, key, destination):
    report = audit(work, key)
    destination.mkdir(parents=True)
    for name in ("build.json", key + ".jsonl"):
        (destination / name).write_bytes((work / name).read_bytes())
    require(
        summary(destination, key)
        == {k: v for k, v in report.items() if k != "endpoint"},
        "trace changed",
    )
    (destination / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("key", choices=PLAN)
    cli.add_argument("destination", type=Path)
    a = cli.parse_args()
    print(retain(a.work, a.key, a.destination)["outcome"])
