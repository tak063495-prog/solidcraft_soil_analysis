"""Measure accumulated preconditioner drift between two consecutive saved states."""

import argparse
import hashlib
import os
import shutil
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, replay, run_trials, sources
from parent_probe import REFERENCE, TRIAL, controls, expected, inputs

EVIDENCE = HERE / "span-evidence"
TARGET = EVIDENCE / "target.json"
METHOD = "drop3_200"


def records():
    job, origin = controls()
    require(
        replay.sha(TARGET)
        == "0e236385f6d0460af8483e5fb4b19cadeeb1273926a0b3f590f0b0d3b43f80ff",
        "target changed",
    )
    target = load(TARGET)
    require(
        target["job_id"] == job["job_id"]
        and target["generation"] == origin["generation"] + 1,
        "not adjacent",
    )
    require(
        replay.sha(EVIDENCE / "live.jsonl")
        == "2c6c50d46cbaa75524d43c25912c5cb264709800d298819a7450bd9791b9e2be",
        "changed reference history",
    )
    return origin, target


def trial():
    parent = (HERE / "parent.rs").read_text(encoding="utf8")
    marker = "    let (report, count) = equilibrate("
    require(parent.count(marker) == 1, "parent probe changed")
    return parent.split(marker)[0] + (HERE / "span_tail.rs.inc").read_text(
        encoding="utf8"
    )


def manifest():
    files = expected()
    files[TRIAL] = hashlib.sha256(trial().encode()).hexdigest()
    return files


def verify(folder, ref):
    require(ref == TARGET, "different span")
    inputs(folder, REFERENCE)
    _, target = records()
    require(
        replay.sha(folder / target["checkpoint"]) == target["checkpoint_sha256"],
        "wrong target",
    )


def prepare(first, last, work):
    runs = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(runs)
        and work != runs
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build only",
    )
    origin, target = records()
    inputs(first, REFERENCE)
    require(
        replay.sha(last / target["checkpoint"]) == target["checkpoint_sha256"],
        "wrong endpoint",
    )
    replay.assemble(work)
    (work / TRIAL).write_text(trial(), encoding="utf8", newline="\n")
    require(sources(work) == manifest(), "source changed")
    data = work / "data"
    data.mkdir()
    for src, name in [
        (first, "mesh.json"),
        (first, origin["checkpoint"]),
        (last, target["checkpoint"]),
    ]:
        shutil.copyfile(src / name, data / name)
    verify(data, TARGET)


def execute(work):
    data = work / "data"
    verify(data, TARGET)
    require(
        sources(work) == manifest() and not (work / "build.json").exists(),
        "unverified sources or existing build",
    )
    run_trials(data, work, [METHOD], reference=TARGET, verify=verify)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("first", "last", "work"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    prepare(args.first.resolve(), args.last.resolve(), work)
    execute(work)
