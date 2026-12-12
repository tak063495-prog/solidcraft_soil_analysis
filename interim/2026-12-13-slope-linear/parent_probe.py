"""Revisit an immutable copy of recovery generation four, in a private build."""

import argparse
import os
import shutil
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, replay, run_trials, sources
from screen import TRIAL

FOLDER = HERE / "parent-evidence"
REFERENCE = FOLDER / "recovery.json"
PLAN = ["ilu0", "drop3_200"]
HASHES = {
    "job.json": "e785a44af07eb1c072b35e56aba341bf83d45d9c669e06e901f85e04969d25c9",
    "recovery.json": "5f33fd6ad03d358bdc9ea64a2030a25206014a0f6e1069fd60734fe80359f1f7",
    "original.jsonl": "bb67998b228dcb75007c9fe34d273b219012acf00e7a514c06d20a96f11401d2",
}


def controls():
    for name, h in HASHES.items():
        require(replay.sha(FOLDER / name) == h, "different reference " + name)
    job, record = load(FOLDER / "job.json"), load(REFERENCE)
    require(
        job["job_id"] == record["job_id"] and record["generation"] == 4, "different job"
    )
    files = job["binding"]["files_sha256"]
    require(
        files["inputs/case.json"] == replay.sha(FOLDER / "case.json"), "case changed"
    )
    return job, record


def inputs(folder, reference):
    job, record = controls()
    require(
        reference == REFERENCE
        and replay.sha(folder / "mesh.json")
        == job["binding"]["files_sha256"]["inputs/mesh.json"]
        and replay.sha(folder / record["checkpoint"]) == record["checkpoint_sha256"],
        "parent changed",
    )


def expected():
    original = load(HERE / "evidence/new-build.json")["files"]
    original[TRIAL] = replay.sha(HERE / "parent.rs")
    return original


def execute(folder, directory):
    runs = (ROOT / "runs").resolve()
    require(
        directory != runs
        and directory.is_relative_to(runs)
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build required",
    )
    inputs(folder, REFERENCE)
    replay.assemble(directory)
    shutil.copyfile(HERE / "parent.rs", directory / TRIAL)
    require(sources(directory) == expected(), "different parent probe")
    run_trials(folder, directory, PLAN, reference=REFERENCE, verify=inputs)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("directory", type=Path)
    args = cli.parse_args()
    execute(args.folder.resolve(), args.directory.resolve())
