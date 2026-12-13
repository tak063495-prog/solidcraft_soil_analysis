"""Audit a cooperative stop during C-01 opening and a separate durable restart."""

import argparse
import json
from pathlib import Path

from boundary_cli import attempts, deterministic, verify_trials
from current_audit import replay
from fixed_transfer import NINETY, location, opening, validated
from midpoint_cli import Endpoints, compare_trials, job_data, job_header
from uniform import CAP, GROUND, HERE, MESH, read, require, save, sha

N = 256


def bound(job, files, parent, finished):
    binding, status = job_header(job)
    require(
        binding["parent_job_id"] == parent
        and binding["checkpoint_interval"] == N
        and binding["files_sha256"] == files
        and all(sha(job / name) == value for name, value in files.items()),
        "different parent, inputs, interval or executable",
    )
    state, filename, result = (
        ("succeeded", "result.json", "complete")
        if finished
        else ("checkpointed", "checkpoint.json", "checkpoint")
    )
    require(
        status["state"] == state and status["artifact"] == filename, "wrong job state"
    )
    artifact = job / filename
    digest = status["artifact_sha256"]
    require(sha(artifact) == digest, "changed artifact")
    record = job_data(job)
    trace = record["job"]
    require(
        record["sha256"] == digest
        and record["status"] == result
        and trace["id"] == status["job_id"]
        and trace["events"] == status["progress_events"],
        "different job progress",
    )
    data = deterministic(artifact.read_bytes())
    run = data if finished else data["run"]
    require(
        sha(artifact) == digest
        and run["complete"] is finished
        and run["case"] == opening(N)
        and run["provenance"] == binding["identity"],
        "different case or identity",
    )
    return run, {**trace, "artifact_sha256": digest}


def continuation(prefix, full, inherited):
    require(
        0 < inherited == len(prefix) < len(full) and prefix == full[:inherited],
        "inherited trials changed",
    )
    last = prefix[-1]
    first = full[inherited]
    require(
        last["accepted"]
        and last["stage"] == first["stage"] == "open"
        and 0 < last["progress_to"] == first["progress_from"] < 1,
        "not a continuous interior opening",
    )
    return last["progress_to"]


def audit(work, source, destination):
    trial = validated(work)["levels"][str(N)]
    path = location(work, N)
    history = replay(path, trial)
    reference = [
        json.loads(row) for row in (path / "trace.jsonl").read_bytes().splitlines()
    ]
    files = {
        "inputs/mesh.json": sha(MESH),
        "inputs/ground.json": sha(GROUND),
        "inputs/case.json": trial["input_sha256"],
        "solver/soil-fem-3d.exe": read(HERE / "production-wet.json")["solver_sha256"],
    }
    before, parent = bound(source, files, None, False)
    require(parent["inherited"] == 0, "unexpected ancestor")
    files["inputs/checkpoint.json"] = parent["artifact_sha256"]
    after, child = bound(destination, files, parent["id"], True)
    prefix, rows = attempts(before), attempts(after)
    split = continuation(prefix, rows, child["inherited"])
    require(before["frames"] == after["frames"][:2], "changed earlier frames")
    prefix_count = compare_trials(prefix, reference, False)
    count = compare_trials(rows, reference, True)
    require(
        len(rows) == trial["attempts"]
        and count == trial["accepted"]
        and all(sum(v.values()) <= CAP for v in verify_trials(after).values()),
        "different totals",
    )
    return {
        "opening_sha256": sha(NINETY),
        "binding": files,
        "level": N,
        "parent": parent,
        "child": child,
        "opening_progress": split,
        "inherited_accepted": prefix_count,
        "attempts": len(rows),
        "accepted": count,
        "endpoint_matches": Endpoints(history).check(after["frames"], True),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "source", "destination", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = audit(
        args.work.resolve(), args.source.resolve(), args.destination.resolve()
    )
    if args.check:
        require(read(args.output) == result, "different restart evidence")
    else:
        save(args.output, result)
    print(result["attempts"], result["accepted"], result["endpoint_matches"])
