"""Verify each refreshed Armijo test, the exact parent and the common-load fields."""

import argparse
import gzip
import hashlib
import json
import math
import re
from itertools import islice
from pathlib import Path

from compare import canonical, events, load, require
from recheck import CASES, ENDPOINTS, JOB, REFERENCE, check
from retain_audit import (
    check_settings,
    checked_history,
    normalized,
    partitions,
    read_snapshot,
    summarize,
    verified_job,
)
from spacing_audit import verify_loads
from span_fields import state, validate_state

# Half-open slices of the published log, indexed from zero.
CONTROL = {
    "late": (
        1973,
        1996,
        "b13372ce4f4ec194f84bac56fb6701a71ef18e220a564ecfe4666eb1847ca999",
    ),
    "span": (
        1463,
        1587,
        "90a06d99a9fa0948a11afcb9924b1c2b0bd64b42e03bedf13ef474b26607227e",
    ),
    "onset": (
        225,
        407,
        "29c6727cbff01705f217ed1a9e65441b02eba78b11d3b25ace4aeeab6eb6b59e",
    ),
}
STEP = "material_repartition_step"
RETAIN = "material_repartition_retain"


def control(mode, raw):
    begin, end, digest = CONTROL[mode]
    require(hashlib.sha256(raw).hexdigest() == digest, "changed control")
    rows = [json.loads(s) for s in raw.splitlines()]
    require(
        len(rows) == end - begin
        and all(
            row["job_id"] == JOB and row["sequence"] == i
            for i, row in enumerate(rows, begin + 1)
        ),
        "wrong job or sequence",
    )
    return [row["progress"] for row in rows]


def clean(trial, base):
    out = []
    changes = []
    for i, e in enumerate(trial):
        if e["kind"] != "recheck":
            if e.get("reason") in (RETAIN, STEP):
                require(i > 0 and trial[i - 1]["kind"] == "recheck", "missing recheck")
                # The original progress parser has no marker for this experimental
                # direction. Its disposition is verified and preserved separately.
                if e["reason"] == STEP:
                    e = e | {"reason": None}
            out.append(e)
            continue
        require(i >= 2 and i + 1 < len(trial), "incomplete recheck")
        old, linear, new = trial[i - 2], trial[i - 1], trial[i + 1]
        if not changes:
            require(
                [normalized(x) for x in trial[:i]] == [normalized(x) for x in base[:i]],
                "different solve before first repartition",
            )
        require(
            old["kind"] == new["kind"] == "newton"
            and linear["kind"] == "linear_solved"
            and old["progress"]
            == linear["progress"]
            == new["progress"]
            == e["progress"]
            and old["newton_iteration"]
            == linear["newton_iteration"]
            == e["iteration"]
            == new["newton_iteration"] - 1
            and old["relative_force_residual"] == e["before"]
            and new["maximum_material_partitions"]
            == e["maximum"]
            >= old["maximum_material_partitions"],
            "misplaced recheck",
        )
        alpha = e["alpha"]
        trial_force = e["trial"]
        current = e["refreshed"]
        require(
            type(e["take"]) is bool
            and 0 < alpha <= 1
            and math.isfinite(current)
            and current >= 0
            and (
                trial_force is None or (math.isfinite(trial_force) and trial_force >= 0)
            ),
            "invalid recheck",
        )
        accept = (
            current > 1e-8
            and trial_force is not None
            and trial_force < min(current, e["before"]) * (1 - 1e-4 * alpha)
        )
        require(
            e["take"] is accept
            and new["reason"] == (STEP if accept else RETAIN)
            and new["relative_force_residual"] == (trial_force if accept else current),
            "inconsistent refreshed decision",
        )
        changes.append(e)
    require(changes, "proposal not exercised")
    return out, changes


def stats(body, start):
    rows, end = summarize(body, start)
    require(
        all(
            r["newton"] <= 35
            and (r["linear_max"] is None or r["linear_max"] <= 1e-10)
            and (r["verdict"] != "ok" or r["force"] <= 1e-8)
            for r in rows
        ),
        "changed limits",
    )
    return {
        "accepted": sum(r["verdict"] == "ok" for r in rows),
        "rejected": sum(r["verdict"] != "ok" for r in rows),
        "progress": end,
        "gmres": sum(r["linear"] for r in rows),
        "solves": sum(x["kind"] == "linear_solved" for x in body),
        "rejected_gmres": sum(r["linear"] for r in rows if r["verdict"] != "ok"),
        "trials": rows,
    }


def compare(mode, base, probe, binary, settings):
    source, *trace, last = probe
    _, limit, _, start, _, end, digest, _ = CASES[mode]
    check_settings(settings)
    require(
        settings["geostatic_retain_iterate"] is True
        and source["settings"] == settings
        and source["binary"] == binary
        and source["kind"] == "source"
        and source["result"] == digest
        and re.fullmatch("[0-9a-f]{64}", source["parent"]),
        "different source",
    )
    body, changes = clean(trace, base)
    control_report = stats(base, start)
    report = stats(body, start)
    require(
        control_report["progress"] == end
        and control_report["accepted"] == limit
        and last["kind"] == "outcome"
        and last["accepted"] == report["accepted"] <= limit
        and last["progress"] == report["progress"] <= end
        and last["attempts"] == len(report["trials"])
        and re.fullmatch("[0-9a-f]{64}", last["state"]),
        "wrong outcome",
    )
    if report["progress"] == end:
        require(
            last["reason"] == "checkpoint_requested" and body[-1]["kind"] == "accepted",
            "unexpected end",
        )
    return {
        "source": digest,
        "parent": source["parent"],
        "result": last["state"],
        "control": control_report,
        "trial": report,
        "rechecked": len(changes),
        "taken": sum(item["take"] for item in changes),
        "matched": report["progress"] == end,
    }


def archive_run(archive, g, digest, history):
    folder = archive / f"generation-{g}"
    job = verified_job(
        (folder / "job.json").read_bytes(), REFERENCE["files_sha256"]["mesh.json"]
    )
    record, run = read_snapshot(folder, job)
    require(
        job["job_id"] == JOB
        and record["generation"] == g
        and record["checkpoint_sha256"] == digest,
        "different checkpoint",
    )
    attempts = checked_history(run, g * 8, [])
    partitions(attempts, history)
    return run


def write(path, data, verify):
    if verify:
        raw = path.read_bytes()
        require(
            (gzip.decompress(raw) if path.suffix == ".gz" else raw) == data,
            "different evidence",
        )
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)


def audit(work, job, archive, output, verify, modes):
    build = check(work)
    require(build == load(work / "build.json"), "changed build")
    settings = load(job / "inputs/case.json")["settings"]
    results = {}
    raw = {}
    for mode in modes:
        g, _, _, start, _, end, digest, _ = CASES[mode]
        begin, stop, _ = CONTROL[mode]
        with (job / "progress.jsonl").open("rb") as f:
            lines = list(islice(f, stop))
        baseline = b"".join(lines[begin:stop])
        base = control(mode, baseline)
        history = [json.loads(t)["progress"] for t in lines]
        origin = archive_run(archive, g, digest, history[:begin])
        require(
            origin["case"]["settings"] == settings
            and origin["geostatic"]["progress"] == start,
            "wrong parent settings",
        )
        del origin
        probe = events(work / (mode + ".jsonl"))
        report = compare(mode, base, probe, build["binary"], settings)
        item = state(
            work / (mode + "-fields.json"),
            report["result"],
            end=report["trial"]["progress"],
        )
        if mode in ENDPOINTS and report["matched"]:
            run = archive_run(archive, g + 1, ENDPOINTS[mode], history)
            require(run["case"]["settings"] == settings, "different endpoint settings")
            initial = validate_state(run["geostatic"]["last_committed"], end=end)
            report["fields"] = verify_loads(initial, item)
            del initial, run
        del item
        results[mode] = report
        raw[mode + "-base.jsonl.gz"] = baseline
        raw[mode + ".jsonl.gz"] = b"".join(canonical(e) + b"\n" for e in probe)
        print(
            mode,
            report["matched"],
            report["taken"],
            report["rechecked"],
            report["control"]["gmres"],
            report["trial"]["gmres"],
            flush=True,
        )
    if not verify:
        output.mkdir()
    for name, result in (("summary", results), ("build", build)):
        raw[name + ".json"] = (
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        ).encode()
    for name, body in raw.items():
        write(output / name, body, verify)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "job", "archive", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--modes", nargs="+", choices=tuple(CASES), default=tuple(CASES))
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    audit(a.work, a.job, a.archive, a.output, a.check, a.modes)
