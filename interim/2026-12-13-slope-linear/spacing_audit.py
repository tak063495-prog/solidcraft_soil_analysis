"""Compare fixed-width probes with the accepted eighth recovery and archived events."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

from compare import canonical, events, load, require
from experiment import HERE
from retain import REFERENCE
from retain_audit import (
    check_settings,
    checked_history,
    partitions,
    read_snapshot,
    summarize,
    verified_job,
)
from spacing import END, ENDPOINT, JOB, MODES, ORIGIN, START, check
from span_fields import compare_states, state, validate_state

COUNTS = {"coarse": 4, "reference": 8, "fine": 16}
STREAM = "f42af693c56ba7440fdf43d77d4892762634c25af99b570584269f59f69e9d92"
PARENT = "8372bb4093ea0768a6a696933931a7b4df404729a0de0354c8a401f95e43fef7"


def reference():
    raw = gzip.decompress((HERE / "retain-70/retain.jsonl.gz").read_bytes())
    require(hashlib.sha256(raw).hexdigest() == STREAM, "wrong trace")
    stream = []
    for i, line in enumerate(raw.splitlines(), 1):
        row = json.loads(line)
        require(row["job_id"] == JOB and row["sequence"] == i, "wrong published event")
        stream.append(row["progress"])
    ends = [i + 1 for i, row in enumerate(stream) if row["kind"] == "accepted"]
    require(
        stream[ends[55] - 1]["progress"] == START
        and stream[ends[63] - 1]["progress"] == END,
        "wrong stored interval",
    )
    return stream[: ends[63]], stream[ends[55] : ends[63]]


def interval(name, body, outcome=None):
    # summarize uses paths.compress to bind the stage and final residual.
    rows, end = summarize(body, START)
    n = COUNTS[name]
    ok = sum(r["verdict"] == "ok" for r in rows)
    require(
        len(rows) <= n
        and all(r["verdict"] == "ok" for r in rows[:-1])
        and all(
            r["target"] == START + (END - START) * (i + 1) / n
            for i, r in enumerate(rows)
        ),
        "unexpected width or retry",
    )
    require(
        all(
            (r["linear_max"] is None or r["linear_max"] <= 1e-10)
            and (r["verdict"] != "ok" or r["force"] <= 1e-8)
            and r["newton"] <= 35
            for r in rows
        ),
        "residual limit",
    )
    reached = ok == n and end == END
    if outcome is None:
        require(name == "reference" and reached, "unfinished reference")
    else:
        require(
            outcome["kind"] == "outcome"
            and outcome["accepted"] == ok
            and outcome["attempts"] == len(rows)
            and outcome["progress"] == end
            and (
                reached
                and outcome["reason"] == "checkpoint_requested"
                or not reached
                and ok < len(rows)
                and outcome["reason"] == "fixed width rejected"
            ),
            "wrong termination",
        )
    return {
        "width": (END - START) / n,
        "accepted": ok,
        "progress": end,
        "matched": reached,
        "solves": sum(e["kind"] == "linear_solved" for e in body),
        "gmres": sum(row["linear"] for row in rows),
        "trials": rows,
    }


def compare(logs, binary, settings):
    check_settings(settings)
    require(settings["geostatic_retain_iterate"] is True, "retention disabled")
    _, reference_body = reference()
    reports = {"reference": interval("reference", reference_body)}
    require(logs["fine"][0] == logs["coarse"][0], "different initial state")
    for mode in MODES:
        source, *body, outcome = logs[mode]
        require(
            source["kind"] == "source"
            and source["result"] == ORIGIN
            and source["parent"] == PARENT
            and source["binary"] == binary
            and source["settings"] == settings,
            "wrong source",
        )
        reports[mode] = interval(mode, body, outcome)
    return reports


def verify_loads(first, second):
    data = compare_states(first, second)
    for k in (
        "applied_nodal_load_kn",
        "geostatic_release_load_kn",
        "excavation_release_load_kn",
    ):
        require(data["fields"][k]["max_absolute"] == 0, "different force inputs")
    return data


def baseline(archive):
    folder = archive / "generation-8"
    job = verified_job(
        (folder / "job.json").read_bytes(), REFERENCE["files_sha256"]["mesh.json"]
    )
    pointer, run = read_snapshot(folder, job)
    require(
        job["job_id"] == JOB and pointer["checkpoint_sha256"] == ENDPOINT,
        "wrong endpoint",
    )
    trials = checked_history(run, 64, [])
    partitions(trials, reference()[0])
    return run["case"]["settings"], validate_state(
        run["geostatic"]["last_committed"], end=END
    )


def audit(work, archive, output, verify):
    build = check(work)
    require(load(work / "build.json") == build, "unexpected executable")
    settings, center = baseline(archive)
    logs = {m: events(work / (m + ".jsonl")) for m in MODES}
    reports = compare(logs, build["binary"], settings)
    fields = {}
    for mode in MODES:
        report = reports[mode]
        item = state(
            work / (mode + "-fields.json"),
            logs[mode][-1]["state"],
            end=report["progress"],
        )
        if report["matched"]:
            # Adjacent differences use the finer result as denominator.
            left, right = (item, center) if mode == "fine" else (center, item)
            fields[mode] = verify_loads(left, right)
            del left, right
        del item
    summary = {
        "origin": ORIGIN,
        "endpoint": ENDPOINT,
        "trace": STREAM,
        "reports": reports,
        "fields": fields,
    }
    if not verify:
        output.mkdir()
    for name, items in logs.items():
        path = output / (name + ".jsonl.gz")
        raw = b"".join(canonical(e) + b"\n" for e in items)
        if verify:
            require(gzip.decompress(path.read_bytes()) == raw, "different events")
        else:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
    for name, obj in (("summary", summary), ("build", build)):
        path = output / (name + ".json")
        raw = (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode()
        if verify:
            require(path.read_bytes() == raw, "different comparison")
        else:
            with path.open("xb") as f:
                f.write(raw)
    for name, row in reports.items():
        print(name, row["matched"], row["solves"], row["gmres"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "archive", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    audit(a.work, a.archive, a.output, a.check)
