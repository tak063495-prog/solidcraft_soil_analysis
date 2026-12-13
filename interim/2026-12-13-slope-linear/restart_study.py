"""One unchanged minimum increment after the generation 66 GMRES limit."""

import argparse
import shutil
import subprocess
from pathlib import Path

from compare import events, load, require
from experiment import HERE, replay, sources
from parent_probe import TRIAL, controls, expected
from secant import binary, prepare, private

PROBE = HERE / "restart.rs"
PLAN = ("r60", "r120", "r180")
SLOT = "recovery-checkpoint-0.json"
FILES = {
    "recovery.json": "758d1060e8260f20f6855b2de6ee8c70800aa7f47a088a8e178f94c7d800ed7d",
    SLOT: "fd9dbd827be077975d51bfe00c6f81b4befb6248db121ed41d76d20441a18ebd",
    "progress.jsonl": "a7f7999e0bb67707321de8c16484bf6fcbcb382c54743bd64a8cef5f2265d40a",
    "status.json": "b904fe42253bcb7a29363294e60a687ead1c78e2cb80bac62632ed97e3881e29",
    "incomplete.json": "1be560104f395a303e05e265ee003eb7e24c0936d8707b7be2a88410605e2a46",
}
START = 3926 / 4096
GOAL = 3927 / 4096
REASON = "GMRES iteration limit 3000; true residual=1.394839507845043e-10"


def manifest():
    files = expected()
    files[TRIAL] = replay.sha(PROBE)
    return files


def evidence(path):
    job, _ = controls()
    require(load(path / "job.json") == job, "different h9 job")
    for file, digest in FILES.items():
        require(replay.sha(path / file) == digest, "changed " + file)
    files = job["binding"]["files_sha256"]
    require(
        replay.sha(path / "mesh.json") == files["inputs/mesh.json"], "different mesh"
    )
    return job


def validate(work):
    private(work)
    evidence(work)
    build = load(work / "build.json")
    require(
        build["files"] == manifest() == sources(work)
        and replay.sha(binary(work)) == build["binary"],
        "different diagnostic build",
    )
    return build


def setup(work, job):
    private(work)
    require(not work.exists(), "new private build required")
    require(load(job / "job.json") == controls()[0], "wrong original")
    require(
        replay.sha(job / "status.json") == FILES["status.json"], "not the recorded stop"
    )
    prepare(work, probe=PROBE, files=manifest)
    for name in ["job.json", *FILES]:
        shutil.copyfile(job / name, work / name)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    validate(work)


def run(work, mode):
    require(mode in PLAN, "unknown GMRES restart")
    build = validate(work)
    require(not (work / "stop").exists(), "stop requested")
    trace = work / (mode + ".jsonl")
    with trace.open("xb") as output:
        subprocess.run([binary(work), work, mode], stdout=output, check=True)
    require(build == validate(work), "changed files during test")
    result = events(trace)[-1]
    require(result["kind"] == "outcome", "no trial outcome")
    print(mode, result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--prepare", type=Path, metavar="FAILED_JOB")
    action.add_argument("--run", choices=PLAN)
    args = parser.parse_args()
    if args.prepare:
        setup(args.work.resolve(), args.prepare)
    else:
        run(args.work.resolve(), args.run)
