"""Isolate load subdivision from prediction in a private 1,200-element build."""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

from secant_path import HERE, RECEIPT, read, require, sha

sys.path.insert(0, str(HERE.with_name("2026-12-13-slope-linear")))
from combined import REVISION, manifest
from experiment import frozen, sources
from secant import binary, private

TRIAL = "src/stages/trial.rs"
STAGES = "src/stages.rs"
START = "recovery-checkpoint-0.json"
DIGEST = "ec8a89bbfcb4b664e846de4ec7313d98e405585063d1d6c8af56040b6838b0e3"
PROBE = HERE / "matched.rs"
ORIGINAL = "        let sum = report.progress + report.next_increment;"
PATCH = """        // Private comparison only. Respect any smaller cutback.
        let cap = if report.progress >= 126. / 128. {
            1. / 1024.
        } else if report.progress >= 125. / 128. {
            1. / 512.
        } else {
            1. / 128.
        };
        let sum = report.progress + report.next_increment.min(cap);"""


def assemble(work):
    private(work)
    frozen(work, REVISION)
    shutil.copyfile(PROBE, work / TRIAL)
    expected = manifest()
    expected[TRIAL] = sha(PROBE)
    require(sources(work) == expected, "unexpected production source")
    path = work / STAGES
    raw = path.read_bytes()
    require(raw.count(ORIGINAL.encode()) == 1, "different geostatic loop")
    path.write_bytes(raw.replace(ORIGINAL.encode(), PATCH.encode()))


def expected_files():
    wanted = manifest()
    wanted[STAGES] = "165a84885eabe804ab2f6c0a0fc96bfd0253e6f1a1d43baa8589d0d2e1fc4f9e"
    wanted[TRIAL] = "79707079d431974e1e50e1066469f323335ac4b46969e236f33a5b5703e9e295"
    require(sha(PROBE) == wanted[TRIAL], "changed comparison driver")
    return wanted


def build(work):
    private(work)
    files = expected_files()
    require(sources(work) == files, "changed production build")
    return {"files": files, "binary": sha(binary(work))}


def prepare(work):
    assemble(work)
    require(sources(work) == expected_files(), "unexpected edited sources")
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        cwd=work,
        check=True,
    )
    bind(work)


def write(file, data):
    with file.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)


def bind(work):
    write(work / "build.json", build(work))


def receipt():
    require(
        sha(RECEIPT)
        == "c674401092ef362df1fa01cc8957910c1daef4d89dc4bb7ade89e78a9401907b",
        "wrong job",
    )
    return read(RECEIPT)


def validate(work):
    info = build(work)
    job = receipt()
    require(
        info == read(work / "build.json")
        and sha(work / START) == DIGEST
        and sha(work / "mesh.json") == job["files_sha256"]["mesh.json"],
        "changed build or input",
    )
    return info


def run(work, job, parent):
    private(work)
    require(not (work / "stop").exists(), "stop requested")
    require(
        sha(job / "job.json") == sha(parent / "job.json") == receipt()["binding_sha256"]
        and sha(parent / "recovery.json")
        == "f04543e172fea358a10a26e1bc1fcd3a0919ff44e5ae1e1e8308f3e2e69e2ec9",
        "different origin",
    )
    for src in [job / "inputs/mesh.json", parent / START]:
        with src.open("rb") as incoming, (work / src.name).open("xb") as out:
            shutil.copyfileobj(incoming, out)
    before = validate(work)
    require(not (work / "stop").exists(), "stop requested")
    with (work / "trial.jsonl").open("xb") as f:
        subprocess.run([binary(work), work, "matched"], stdout=f, check=True)
    require(before == validate(work), "changed inputs during trial")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--prepare", action="store_true")
    action.add_argument("--run", nargs=2, type=Path, metavar=("JOB", "GENERATION4"))
    args = cli.parse_args()
    if args.prepare:
        prepare(args.work.resolve())
    else:
        run(args.work.resolve(), *args.run)
