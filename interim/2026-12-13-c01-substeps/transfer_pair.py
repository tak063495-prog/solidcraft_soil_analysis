"""Compare the reduced opening route with identical instrumentation and no proposal."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from assess import audit_case, score
from closing_root import CONTROL, EVENT
from current_root import inventory
from transfer import LEVELS, folder, original, transfer_case, verify
from uniform import ROOT, binary, read, require, run_case, save, sha


def check_sources(candidate, base):
    build = verify(candidate)
    before = inventory(base)
    after = inventory(candidate)
    require(
        before.keys() == after.keys()
        and {k for k in before if before[k] != after[k]} == {EVENT, CONTROL},
        "unexpected solver delta",
    )
    for name in EVENT, CONTROL:
        require(before[name] == build["original"][name], "legacy event source")
    return before


def prepare(candidate, base):
    require(
        base.is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build only",
    )
    verify(candidate)
    base.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(candidate / name, base / name)
    for name in ("src", "examples"):
        shutil.copytree(candidate / name, base / name)
    for name in (CONTROL, EVENT):
        shutil.copyfile(candidate / "controls" / name, base / name)
    sources = check_sources(candidate, base)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--offline",
            "--locked",
            "--example",
            "c01_methods",
        ],
        cwd=base,
        check=True,
    )
    require(check_sources(candidate, base) == sources, "source changed during build")
    save(
        base / "build.json",
        {
            "compiled": sources,
            "driver_sha256": sha(binary(base)),
            "candidate_build_sha256": sha(candidate / "build.json"),
            "candidate_study_sha256": sha(candidate / "transfer.json"),
        },
    )


def confirm(candidate, base):
    build = read(base / "build.json")
    require(
        check_sources(candidate, base) == build["compiled"]
        and sha(binary(base)) == build["driver_sha256"]
        and sha(candidate / "build.json") == build["candidate_build_sha256"]
        and sha(candidate / "transfer.json") == build["candidate_study_sha256"],
        "wrong paired control",
    )
    return build


def measure(candidate, base):
    build = confirm(candidate, base)
    paired = read(candidate / "transfer.json")
    levels = {}
    histories = []
    for n in LEVELS:
        job = folder(base, n)
        result, history = audit_case(job, n, transfer_case(n), original("original", n))
        other = paired["levels"][str(n)]
        for key in ("source_sha256", "input_sha256"):
            require(result[key] == other[key], "unpaired " + key)
        require(
            sha(folder(candidate, n) / "input.json") == result["input_sha256"],
            "paired input changed",
        )
        levels[str(n)] = result
        histories.append(history)
    return {
        "build": build,
        "levels": levels,
        **score(histories),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("base", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--prepare", action="store_true")
    group.add_argument("--level", type=int, choices=LEVELS)
    args = parser.parse_args()
    candidate, base = args.candidate.resolve(), args.base.resolve()
    if args.prepare:
        prepare(candidate, base)
    elif args.level:
        confirm(candidate, base)
        job = folder(base, args.level)
        run_case(base, job, transfer_case(args.level))
        print(args.level, read(job / "result.json")["complete"], flush=True)
    else:
        study = measure(candidate, base)
        save(base / "baseline.json", study)
        print(study["meets_on_prefix"], study["finite_three_level_gate"], flush=True)
