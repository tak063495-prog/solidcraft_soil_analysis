"""Separate the one-sided location estimate from the edge-distance condition."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from closing_root import BRANCH, CONTROL, EVENT, replace
from current_root import inventory
from transfer import LEVELS, folder, transfer_case, verify
from uniform import ROOT, binary, read, require, run_case, save, sha

MODES = ("slope", "distance")
GUARD, PREDICT = BRANCH.split(
    "                        friction_event::closing_fraction", 1
)
PREDICT = "                        friction_event::closing_fraction" + PREDICT
ORIGINAL = "                        friction_event::opening_fraction(gaps, half)"


def variant(code, mode):
    require(mode in MODES, "unplanned change")
    return replace(code, BRANCH, PREDICT if mode == "slope" else GUARD + ORIGINAL)


def sources(candidate, work, mode):
    report = verify(candidate)
    current = inventory(work)
    original = report["compiled"]
    expected = {CONTROL} if mode == "slope" else {CONTROL, EVENT}
    require(
        current.keys() == original.keys()
        and {k for k, v in current.items() if v != original[k]} == expected,
        "source changes",
    )
    if mode == "distance":
        require(
            current[EVENT] == report["original"][EVENT], "unexpected root calculation"
        )
    require(
        (work / CONTROL).read_text(encoding="utf8")
        == variant((candidate / CONTROL).read_text(encoding="utf8"), mode),
        "wrong factors",
    )
    return current


def prepare(candidate, work, mode):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build only",
    )
    verify(candidate)
    work.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(candidate / name, work / name)
    for name in ("src", "examples"):
        shutil.copytree(candidate / name, work / name)
    code = variant((candidate / CONTROL).read_text(encoding="utf8"), mode)
    (work / CONTROL).write_text(code, encoding="utf8", newline="\n")
    if mode == "distance":
        shutil.copyfile(candidate / "controls" / EVENT, work / EVENT)
    before = sources(candidate, work, mode)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--example",
            "c01_methods",
        ],
        cwd=work,
        check=True,
    )
    require(sources(candidate, work, mode) == before, "build changed")
    save(
        work / "build.json",
        {
            "driver_sha256": sha(binary(work)),
            "compiled": before,
            "mode": mode,
            "candidate_sha256": sha(candidate / "transfer.json"),
        },
    )


def confirm(candidate, work, mode):
    build = read(work / "build.json")
    require(
        build["mode"] == mode
        and build["compiled"] == sources(candidate, work, mode)
        and build["candidate_sha256"] == sha(candidate / "transfer.json")
        and build["driver_sha256"] == sha(binary(work)),
        "unmatched experiment",
    )
    return build


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mode", choices=MODES)
    parser.add_argument("--level", type=int, choices=LEVELS)
    args = parser.parse_args()
    candidate, work = args.candidate.resolve(), args.work.resolve()
    if args.level is None:
        prepare(candidate, work, args.mode)
    else:
        confirm(candidate, work, args.mode)
        job = folder(work, args.level)
        run_case(work, job, transfer_case(args.level))
        print(args.mode, args.level, read(job / "result.json")["complete"], flush=True)
