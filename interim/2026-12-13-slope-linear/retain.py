"""Retain feasible Newton iterates over one frozen interval or the next trial."""

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from compare import load, require
from experiment import HERE, PREVIOUS, ROOT, frozen, replay, sources

REVISION = "4c2e6cb60d333441c3e1dd4ed203a051a1984169"
DIGEST = "265e761cff405a5836f1f37d3418ac5c2adcd70364149562fff5687ceb893a3b"
RUN = "1bde2f7dec17f2257161e976e8fbd056b315210638dad84d73814cf86968d79f"
NEXT_DIGEST = "94fcac9340730d61785fb121fa6ae768704a4bddb5d0e7ca53789f8f07f92007"
NEXT_RUN = "c3477c7baf4f19bb2d183a7674e5d95ed8c04b65b28548b6935320c57a2f40d8"
PATCHED = "f1dc76340870a094dccc08fbea6152bf532f509d056e5951cfc5e46b4396d8d3"
REFERENCE = load(PREVIOUS / "secant-r180-input.json")
BINARY = "target/release/examples/replay" + (".exe" if sys.platform == "win32" else "")


def entry(generation):
    text = (HERE / "retain.rs").read_text(encoding="utf8")
    require(generation in (19, 20), "unexpected parent generation")
    if generation == 20:
        # A separate experiment starting at the real generation 20. The previous
        # probe's outcome must never become an input to this comparison.
        for old, new in (
            (DIGEST, NEXT_DIGEST),
            (RUN, NEXT_RUN),
            ("count, 156", "count, 164"),
            ("0.947265625", "0.962890625"),
            ("Some(old), Some(8)", "Some(old), Some(1)"),
        ):
            require(text.count(old) == 1, "unexpected standalone probe")
            text = text.replace(old, new)
    return text.encode()


def inputs(work, mesh, archive, generation):
    digest, run = (DIGEST, RUN) if generation == 19 else (NEXT_DIGEST, NEXT_RUN)
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root) and work != root and not work.exists(),
        "new work folder under runs required",
    )
    require(
        replay.sha(mesh) == REFERENCE["files_sha256"]["mesh.json"], "different mesh"
    )
    manifest = load(archive / "recovery.json")
    require(
        manifest["generation"] == generation
        and manifest["job_id"] == REFERENCE["job_id"]
        and manifest["checkpoint"] == f"recovery-checkpoint-{generation % 2}.json"
        and manifest["checkpoint_sha256"] == digest
        and manifest["run_sha256"] == run,
        "different recovery",
    )
    origin = archive / manifest["checkpoint"]
    require(replay.sha(origin) == digest, "different archived checkpoint")
    return origin


def prepare(work, mesh, archive, generation=19):
    main = entry(generation)
    origin = inputs(work, mesh, archive, generation)
    frozen(work, REVISION)
    trial = work / "src/stages/trial.rs"
    trial.write_bytes(main)
    source = work / "src/stages.rs"
    code = source.read_bytes()
    anchor = b"                    u = constrained_start.clone();"
    require(code.count(anchor) == 1, "unexpected restart site")
    source.write_bytes(
        code.replace(anchor, (HERE / "retain.rs.inc").read_bytes().rstrip())
    )
    require(replay.sha(source) == PATCHED, "different partition treatment")
    shutil.copyfile(mesh, work / "mesh.json")
    shutil.copyfile(origin, work / "origin.json")


def check(work, generation=19):
    digest = DIGEST if generation == 19 else NEXT_DIGEST
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "origin.json") == digest
        and replay.sha(work / "src/stages.rs") == PATCHED
        and (work / "src/stages/trial.rs").read_bytes() == entry(generation),
        "changed input",
    )
    return {
        "revision": REVISION,
        "files": sources(work),
        "binary": replay.sha(work / BINARY),
        "checkpoint": digest,
    }


def execute(work, verify, modes):
    require(not os.environ.get("CARGO_TARGET_DIR"), "isolated target required")
    before = sources(work)
    subprocess.run(
        ["cargo", "build", "--locked", "--release", "--offline", "--example", "replay"],
        cwd=work,
        check=True,
    )
    meta = verify(work)
    require(meta["files"] == before, "sources changed")
    with (work / "build.json").open("x", encoding="utf8", newline="\n") as f:
        f.write(json.dumps(meta, indent=2) + "\n")
    for mode in modes:
        require(not (work / "stop").exists(), "stopped before trial")
        with (work / f"{mode}.jsonl").open("xb") as stream:
            subprocess.run(
                [work / BINARY, work, mode], check=True, cwd=work, stdout=stream
            )
        require(verify(work) == meta, "changed during probe")


def run(work, generation=19):
    execute(work, lambda folder: check(folder, generation), ("retain",))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("archive", type=Path)
    cli.add_argument("--generation", type=int, choices=(19, 20), default=19)
    args = cli.parse_args()
    folder = args.work.resolve()
    prepare(folder, args.mesh.resolve(), args.archive.resolve(), args.generation)
    run(folder, args.generation)
