"""Replay the final Aitken rejection with an isolated cap of 60 Newton corrections."""

import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from compare import load, require
from experiment import HERE, frozen, replay, sources
from parent_probe import TRIAL
from secant import binary, private

REV = "0071e5652b3f739f396ddd947fb0fd755933d91c"
PROBE = HERE / "aitken_stop.rs"
JOB = "0c99e1cc692c7ef68bcef912f23683c4b6c3b725b663c725a7bdab5b1cd215df"
FILES = {
    "status.json": "5e77f7f3e374fce3e0f10bdb76a48002fcb3bb2fbc45feb057597a1f432ec952",
    "progress.jsonl": "e32f7cad69a63aee74a63c1879339c90dbe2d471f4943998fe803867f27eb35b",
    "incomplete.json": "bc6523f9d97d9f8ae590bd957be3a6f10c447849379479e52091ea93ac799bcc",
    "inputs/mesh.json": "1c3d5833c84b7bc91fc043e9ed86ffb1b5e8f6b4f6cfdd88616d267cf682c14d",
    "inputs/case.json": "39ddec3e479d708e6a564f1c60244dd539c7076d97168510f60897c3b72915c1",
}


def assemble(folder):
    frozen(folder, revision=REV)
    shutil.copyfile(PROBE, folder / TRIAL)
    return sources(folder)


def origin(job):
    require(load(job / "status.json")["job_id"] == JOB, "wrong Aitken job")
    for name, digest in FILES.items():
        require(replay.sha(job / name) == digest, "changed file " + name)


def prepare(work, job, *, assembler=assemble):
    private(work)
    origin(job)
    expected = assembler(work)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        cwd=work,
        check=True,
    )
    require(sources(work) == expected, "changed sources")
    with (work / "build.json").open("x", encoding="utf8", newline="\n") as f:
        print(
            json.dumps(
                {
                    "binary": replay.sha(binary(work)),
                    "files": expected,
                    "revision": REV,
                },
                indent=2,
            ),
            file=f,
        )


def validate(work, job, *, assembler=assemble):
    private(work)
    origin(job)
    build = load(work / "build.json")
    with tempfile.TemporaryDirectory(dir=work) as path:
        require(
            assembler(Path(path) / "expected") == sources(work) == build["files"]
            and build["revision"] == REV
            and replay.sha(binary(work)) == build["binary"],
            "different diagnostic build",
        )
    for name in ("inputs/mesh.json", "incomplete.json"):
        require(
            replay.sha(work / Path(name).name) == FILES[name],
            "changed diagnostic input",
        )
    return build


def run(work, job, *, assembler=assemble, mode="n60"):
    build = validate(work, job, assembler=assembler)
    require(not (work / "stop").exists(), "stop requested")
    require(mode in ("n60", "d1024", "d2048"), "unknown cutback")
    output = work / (mode + ".jsonl")
    with output.open("xb") as f:
        subprocess.run([binary(work), work, mode], stdout=f, check=True)
    require(validate(work, job, assembler=assembler) == build, "changed files")
    last = json.loads(output.read_bytes().splitlines()[-1])
    require(last["kind"] == "outcome", "missing result")
    print(last, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    (prepare if args.prepare else run)(args.work.resolve(), args.job.resolve())
