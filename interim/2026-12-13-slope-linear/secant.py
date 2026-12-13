"""Private secant predictor on adjacent recovery generations. Never resume from its output."""

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, frozen, replay, sources
from parent_probe import REFERENCE, TRIAL, controls, expected
from span import EVIDENCE, TARGET, records

EVIDENCE_DIR = HERE / "secant-evidence"
ORIGINS = {"early": (4, 0.4755859375, 585), "late": (45, 0.7958984375, 7059)}
LATE = {
    "origin.json": "ef12d4c23f95b72b624e29d0aeeeefab28c2950d2d6fe1296dd6e9f5a2d70d17",
    "target.json": "f2f9017093c3427f6a668c5deb5c856d9d5a4299b25f63df7e2920a7450b853d",
    "live.jsonl": "e71694c85fe79164a81daf4a1c91cd420bc729ab5f5b5e87c051ee30716ea234",
}
PROBE = HERE / "secant.rs"


def references(label):
    job, _ = controls()
    if label == "early":
        records()
        paths = [REFERENCE, TARGET, EVIDENCE / "live.jsonl"]
    else:
        require(label == "late", " unknown interval")
        paths = [EVIDENCE_DIR / f for f in LATE]
        for path in paths:
            require(replay.sha(path) == LATE[path.name], "changed held-out record")
    for i, p in enumerate(paths[:2]):
        record = load(p)
        require(
            record["generation"] == ORIGINS[label][0] + i
            and record["job_id"] == job["job_id"]
            and record["checkpoint"]
            == f"recovery-checkpoint-{record['generation'] % 2}.json",
            "wrong slot",
        )
    return paths


def manifest():
    files = expected()
    files[TRIAL] = replay.sha(PROBE)
    return files


def binary(work):
    return (
        work
        / "target/release/examples"
        / ("replay.exe" if sys.platform == "win32" else "replay")
    )


def private(work):
    runs = (ROOT / "runs").resolve()
    require(
        work != runs
        and work.is_relative_to(runs)
        and not os.getenv("CARGO_TARGET_DIR"),
        "private build only",
    )


def prepare(work):
    private(work)
    frozen(work)
    shutil.copyfile(PROBE, work / TRIAL)
    require(sources(work) == manifest(), "different implementation")
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        cwd=work,
        check=True,
    )
    bind(work)


def bind(work):
    private(work)
    require(sources(work) == manifest(), "different build")
    with (work / "build.json").open("x", encoding="utf8", newline="\n") as f:
        print(
            json.dumps(
                {"binary": replay.sha(binary(work)), "files": manifest()}, indent=2
            ),
            file=f,
        )


def validate(work, label):
    private(work)
    build = load(work / "build.json")
    require(
        build["files"] == manifest() == sources(work)
        and replay.sha(binary(work)) == build["binary"],
        "changed private solver",
    )
    folder = work / label
    a, b, _ = references(label)
    job, _ = controls()
    require(
        replay.sha(folder / "mesh.json")
        == job["binding"]["files_sha256"]["inputs/mesh.json"],
        "different mesh",
    )
    for name, path in (("origin", a), ("target", b)):
        rec = load(path)
        require(
            replay.sha(folder / (name + ".json")) == replay.sha(path)
            and replay.sha(folder / rec["checkpoint"]) == rec["checkpoint_sha256"],
            "changed recovery data",
        )
    return build


def run(work, label, mesh, first, last):
    private(work)
    require(not (work / "stop").exists(), "stop requested")
    a, b, _ = references(label)
    folder = work / label
    folder.mkdir()
    shutil.copyfile(mesh, folder / "mesh.json")
    for parent, path, name in [(first, a, "origin"), (last, b, "target")]:
        record = load(path)
        require(load(parent / "recovery.json") == record, "different snapshot")
        file = record["checkpoint"]
        shutil.copyfile(path, folder / (name + ".json"))
        shutil.copyfile(parent / file, folder / file)
    before = validate(work, label)
    if (work / "stop").exists():
        raise ValueError("stop requested")
    with (folder / "trial.jsonl").open("xb") as f:
        subprocess.run([binary(work), folder, label], check=True, stdout=f)
    require(validate(work, label) == before, "build changed during run")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    command = cli.add_mutually_exclusive_group(required=True)
    command.add_argument("--prepare", action="store_true")
    command.add_argument("--run", nargs=4, metavar=("NAME", "MESH", "FIRST", "LAST"))
    args = cli.parse_args()
    if args.prepare:
        prepare(args.work.resolve())
    else:
        name, *paths = args.run
        run(args.work.resolve(), name, *map(Path, paths))
