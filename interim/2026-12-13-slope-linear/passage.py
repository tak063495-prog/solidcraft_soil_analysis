"""Audit the first full-step acceptance above the old xy2 stop, without rerunning FEM."""

import argparse
import gzip
import hashlib
import json
import re
import tempfile
from pathlib import Path

from paths import (
    EVIDENCE,
    HERE,
    baseline,
    check_inputs,
    compare,
    compress,
    load,
    progress,
    require,
    totals,
)

OUT = HERE / "passage-evidence"
MANIFEST = EVIDENCE / "aitken-job.json"


def replay_prefix(raw):
    old = gzip.decompress((EVIDENCE / "aitken.jsonl.gz").read_bytes())
    require(raw.startswith(old), "not the original monitored prefix")
    lines = raw.splitlines()
    end = json.loads(lines[-1])
    require(
        raw.endswith(b"\n") and end["progress"]["kind"] == "accepted",
        "end at acceptance",
    )
    status = {
        "job_id": load(MANIFEST)["job_id"],
        "progress_events": len(lines),
        "last_progress": end["progress"],
    }
    trace = {}
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        (folder / "progress.jsonl").write_bytes(raw)
        attempts = progress.rows(progress.diag.job_events(folder, status, trace), False)
    require(
        trace == {"events": len(lines), "sha256": hashlib.sha256(raw).hexdigest()},
        "prefix length or digest",
    )
    return [compress(row) for row in attempts], trace


def assess(rows, ref):
    points = totals(rows)
    first = next(
        i
        for i, r in enumerate(ref["attempts"])
        if r["progress_from"] == ref["progress"]
    )
    old = ref["attempts"][first:]
    new = rows[-1]
    require(
        len(rows) == first + 1
        and new["tag"] == "ok"
        and new["from"] == ref["progress"]
        and new["to"] == old[0]["progress_to"]
        and new["to"] > ref["progress"],
        "not the original failed increment",
    )
    shared = compare([{"rows": rows}, {"rows": []}], ref)
    require(
        shared["original_schedule_prefix"] == first,
        "changed trial schedule before the stop",
    )
    failures = []
    for r in old:
        m = re.fullmatch(
            r"numerical solve failed: Newton iteration limit; material force residual=([0-9eE.+-]+)",
            r["reason"],
        )
        require(
            m
            and 1e-8 < float(m[1]) < float("inf")
            and not r["accepted"]
            and r["progress_from"] == new["from"]
            and r["committed_state_unchanged_on_rejection"],
            "unexpected old stop",
        )
        failures.append({"target": r["progress_to"], "force": float(m[1])})
    require(
        len(failures) == 3
        and failures[-1]["target"] - new["from"]
        == ref["settings"]["minimum_increment"],
        "old cutbacks",
    )
    accepted = []
    for i, (a, b) in enumerate(zip(ref["attempts"][:first], rows[:-1], strict=True), 1):
        if a["accepted"]:
            accepted.append(
                {
                    "attempt": i,
                    "to": b["to"],
                    "before": a["newton_iterations"],
                    "after": len(b["linear"]),
                    "old_force": a["relative_force_residual"],
                    "new_force": b["force"][-1],
                }
            )
    return {
        "common_schedule": first,
        "same_decisions": shared["original_decision_prefix"],
        "accepted_to_parent": accepted,
        "accepted_newton_before": sum(r["before"] for r in accepted),
        "accepted_newton_after": sum(r["after"] for r in accepted),
        "old_rejections": failures,
        "accepted_trial": new,
        "work_to_parent": points[new["from"]],
        "work_to_target": points[new["to"]],
    }


def record(raw):
    rows, trace = replay_prefix(raw)
    return {"job": load(MANIFEST)["job_id"], "trace": trace, **assess(rows, baseline())}


def capture(folder, output):
    ref = baseline()
    job, _, _ = check_inputs(folder, "aitken", ref)
    require(load(folder / "job.json") == load(MANIFEST), "different job")
    snapshot = progress.snapshot(folder, verify=True)
    require(
        snapshot["job"] == job and snapshot["limits"]["geostatic"] == 1e-8,
        "unbound progress",
    )
    target = next(
        a["progress_to"]
        for a in ref["attempts"]
        if a["progress_from"] == ref["progress"]
    )
    lines = []
    with (folder / "progress.jsonl").open("rb") as stream:
        for _ in range(snapshot["trace"]["events"]):
            line = stream.readline()
            event = json.loads(line)["progress"]
            lines.append(line)
            if event["kind"] == "accepted" and event["progress"] > ref["progress"]:
                require(event["progress"] == target, "a smaller step was accepted")
                break
        else:
            raise ValueError("no accepted passage")
    raw = b"".join(lines)
    report = record(raw)
    output.mkdir()
    (output / "events.jsonl.gz").write_bytes(gzip.compress(raw, mtime=0))
    (output / "comparison.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    capture(a.job, a.output)
