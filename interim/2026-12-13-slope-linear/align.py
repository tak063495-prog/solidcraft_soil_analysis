"""Reconstruct missing h9 fields at two loads also reached by the h7 solver."""

import argparse
import shutil
import subprocess
from pathlib import Path

from compare import events, load, require
from experiment import HERE, replay, sources
from parent_probe import TRIAL, controls, expected
from secant import binary, prepare, private

PROBE = HERE / "align.rs"
GENERATIONS = (5, 33)
DIGESTS = {
    5: "7030275ab77fbabddea48ca411a968a158e9813fc5c23f7e5886a177f538cd14",
    33: "e1636e2c061a1bfe23838386836e62737c95168b238315f4a7658e72fcf10f7b",
}


def manifest():
    files = expected()
    files[TRIAL] = replay.sha(PROBE)
    return files


def validate(work, n):
    private(work)
    job, _ = controls()
    build = load(work / "build.json")
    require(
        build["files"] == manifest() == sources(work)
        and replay.sha(binary(work)) == build["binary"],
        "changed build",
    )
    folder = work / str(n)
    rec = load(folder / "recovery.json")
    require(
        load(folder / "job.json") == job
        and rec["job_id"] == job["job_id"]
        and rec["generation"] == n
        and rec["checkpoint"] == "recovery-checkpoint-1.json"
        and replay.sha(folder / rec["checkpoint"])
        == rec["checkpoint_sha256"]
        == DIGESTS[n]
        and replay.sha(folder / "mesh.json")
        == job["binding"]["files_sha256"]["inputs/mesh.json"],
        "incorrect h9 parent",
    )
    return rec, build


def run(work, mesh, parent, n):
    private(work)
    folder = work / str(n)
    require(not (work / "stop").exists(), "stop requested")
    folder.mkdir()
    shutil.copyfile(mesh, folder / "mesh.json")
    for name in ("job.json", "recovery.json", "recovery-checkpoint-1.json"):
        shutil.copyfile(parent / name, folder / name)
    rec, build = validate(work, n)
    trace = folder / "trial.jsonl"
    with trace.open("xb") as output:
        subprocess.run([binary(work), folder, str(n)], check=True, stdout=output)
    require((rec, build) == validate(work, n), "changed input or probe")
    require(
        events(trace)[-1]["state"] == replay.sha(folder / "state.json"),
        "changed sample",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true")
    mode.add_argument("--generation", type=int, choices=GENERATIONS)
    cli.add_argument("--parent", type=Path)
    cli.add_argument("--mesh", type=Path)
    args = cli.parse_args()
    work = args.work.resolve()
    if args.prepare:
        require(
            not work.exists() and not args.parent and not args.mesh, "new build only"
        )
        prepare(work, probe=PROBE, files=manifest)
    else:
        require(args.mesh and args.parent, "mesh and retained h9 parent required")
        run(work, args.mesh, args.parent, args.generation)
