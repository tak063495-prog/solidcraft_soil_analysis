"""Verify the entire R500 replay prefix, each partition decision and matching fields."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

from compare import canonical, events, load, require
from experiment import HERE
from guard500 import ORIGIN, REF, check
from recheck_audit import STEP, stats, write
from retain_audit import (
    checked_history,
    normalized,
    partitions,
    read_snapshot,
    verified_job,
)
from spacing_audit import verify_loads
from span_fields import state, validate_state

REFERENCE = HERE / "recheck-46875" / "recheck500.jsonl.gz"
HISTORY = "803974deb69e2c474c3a39eb725d228147196e789661eb3cf182f56f4f761d8a"
ENDPOINT = "310cc92126a355a049bdf8579ff69a286c4ffa3970844d1579735a84542e008f"
PARENT = "cdf630bacf337967575173fd8c113461905181d9902f48d6068b1e95b55564b1"
START, END = 0.4375, 0.46875


def reference():
    raw = gzip.decompress(REFERENCE.read_bytes())
    require(hashlib.sha256(raw).hexdigest() == HISTORY, "changed original history")
    rows = [json.loads(line) for line in raw.splitlines()[:204]]
    require(
        all(
            row["job_id"] == REF["job_id"] and row["sequence"] == i
            for i, row in enumerate(rows, 1)
        ),
        "wrong sequence",
    )
    return [row["progress"] for row in rows]


def snapshot(archive, gen, history):
    p = archive / f"generation-{gen}"
    job = verified_job((p / "job.json").read_bytes(), REF["files_sha256"]["mesh.json"])
    rec, run = read_snapshot(p, job)
    require(
        job["job_id"] == REF["job_id"]
        and rec["generation"] == gen
        and rec["checkpoint_sha256"] == {1: ORIGIN, 2: ENDPOINT}[gen],
        "different snapshot",
    )
    attempts = checked_history(run, gen * 8, [])
    partitions(attempts, history)
    return run


def verify_group(old, linear, group, following):
    require(
        old["kind"] == "newton"
        and linear["kind"] == "linear_solved"
        and old["progress"] == linear["progress"] == following["progress"] == END
        and old["newton_iteration"] == linear["newton_iteration"]
        and 1 <= len(group) <= 16,
        "misplaced repartition",
    )
    before = old["relative_force_residual"]
    previous = 2.0
    for i, test in enumerate(group):
        trial, refreshed, alpha = test["trial"], test["refreshed"], test["alpha"]
        require(
            type(test["take"]) is bool
            and test["iteration"] == old["newton_iteration"]
            and test["before"] == before
            and math.isfinite(refreshed)
            and refreshed > 1e-8
            and (trial is None or (math.isfinite(trial) and trial >= 0))
            and type(test["peak"]) is int
            and old["maximum_material_partitions"] <= test["peak"] <= 50_000
            and alpha == previous * 0.5
            and (not test["take"] or i == len(group) - 1),
            "invalid line search",
        )
        previous = alpha
        require(
            test["take"]
            is (
                trial is not None
                and trial < min(before, refreshed) * (1 - 1e-4 * alpha)
            ),
            "incorrect Armijo decision",
        )
    if following["kind"] == "newton":
        require(
            following["newton_iteration"] == old["newton_iteration"] + 1,
            "skipped Newton step",
        )
        if group[-1]["take"]:
            require(
                following["reason"] == STEP
                and following["relative_force_residual"] == group[-1]["trial"]
                and following["maximum_material_partitions"] == group[-1]["peak"],
                "unconfirmed step",
            )
        else:
            require(
                following["reason"] is None
                and following["maximum_material_partitions"]
                == old["maximum_material_partitions"],
                "unrestored partition",
            )
    else:
        require(
            following["kind"] == "rejected" and not group[-1]["take"],
            "missing Newton step",
        )


def decisions(trace, control):
    body, group, checks = [], [], []
    for e in trace:
        if e["kind"] == "guard":
            if not checks and not group:
                require(
                    len(body) == 73
                    and list(map(normalized, body))
                    == list(map(normalized, control[: len(body)])),
                    "different path before intervention",
                )
            group.append(e)
            continue
        if group:
            require(len(body) >= 2, "missing linear solve")
            verify_group(body[-2], body[-1], group, e)
            checks.extend(group)
            group = []
        elif e.get("reason") == STEP and e["progress"] == END:
            raise ValueError("unrecorded step")
        body.append(e)
    require(not group and checks, "missing or incomplete decisions")
    return body, checks


def compare(probe, base, binary, settings):
    source, *trace, outcome = probe
    require(
        source["kind"] == "source"
        and source["binary"] == binary
        and source["settings"] == settings
        and source["result"] == ORIGIN
        and source["parent"] == PARENT,
        "incorrect source",
    )
    require(
        len(base) == 178
        and base[69]["kind"] == "accepted"
        and base[69]["progress"] == START
        and base[70]["kind"] == "attempt_started"
        and base[70]["progress"] == END,
        "wrong replay prefix",
    )
    body, checks = decisions(trace, base)
    require(
        len(body) > 70
        and list(map(normalized, body[:70])) == list(map(normalized, base[:70])),
        "changed accepted path",
    )
    control = stats(base[70:], START)
    trial = stats(body[70:], START)
    require(
        control["progress"] == END
        and control["rejected"] == 1
        and outcome["kind"] == "outcome"
        and outcome["reason"] == "checkpoint_requested"
        and outcome["accepted"] == 6 + trial["accepted"] <= 8
        and outcome["attempts"] == 6 + len(trial["trials"])
        and outcome["progress"] == trial["progress"] <= END
        and body[-1]["kind"] == "accepted",
        "inconsistent end of replay",
    )
    return {
        "origin": ORIGIN,
        "parent": source["parent"],
        "control_endpoint": ENDPOINT,
        "candidate_fields": outcome["state"],
        "matched": trial["progress"] == END,
        "control": control,
        "trial": trial,
        "proposals": len(checks),
        "restored": sum(not d["take"] for d in checks),
        "proposed_peak": max(d["peak"] for d in checks),
        "decisions": checks,
    }


def audit(work, archive, output, verify):
    build = check(work)
    require(build == load(work / "build.json"), "changed build")
    history = reference()
    settings = snapshot(archive, 1, history[:26])["case"]["settings"]
    probe = events(work / "guard.jsonl")
    report = compare(probe, history[26:], build["binary"], settings)
    baseline = snapshot(archive, 2, history)
    require(baseline["case"]["settings"] == settings, "changed case")
    second = state(
        work / "candidate-fields.json",
        report["candidate_fields"],
        end=report["trial"]["progress"],
    )
    if report["matched"]:
        first = validate_state(baseline["geostatic"]["last_committed"], end=END)
        report["fields"] = verify_loads(first, second)
    if not verify:
        output.mkdir()
    for name, value in (("summary", report), ("build", build)):
        write(
            output / (name + ".json"),
            (json.dumps(value, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    write(
        output / "guard.jsonl.gz", b"".join(canonical(e) + b"\n" for e in probe), verify
    )
    print(
        report["restored"],
        report["proposals"],
        report["control"]["gmres"],
        report["trial"]["gmres"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "archive", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    audit(a.work, a.archive, a.output, a.check)
