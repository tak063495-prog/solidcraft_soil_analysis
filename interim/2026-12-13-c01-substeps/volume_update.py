"""Build an isolated MC void update experiment from the verified C-01 driver."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from current_root import inventory
from opening import checked
from uniform import (
    HERE,
    LEVELS,
    ROOT,
    binary,
    level_dir,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)

MC = "src/mc.rs"
OLD = b"out.void_ratio = (1. + old.void_ratio) * (-total_vol).exp() - 1.;"
NEW = (
    b"out.void_ratio = old.void_ratio + (1. + old.void_ratio) * (-total_vol).exp_m1();"
)


def candidate(data):
    require(data.count(OLD) == 1, "unexpected material update")
    return data.replace(OLD, NEW)


def verify(base, work, *, source_file=MC, update=candidate):
    source = checked(base)
    build = read(work / "build.json")
    expected = source["compiled"].copy()
    expected[source_file] = sha(work / source_file)
    require(
        (work / source_file).read_bytes() == update((base / source_file).read_bytes())
        and inventory(work) == build["compiled"] == expected
        and build["control"] == sha(HERE / "current.json")
        and build["driver_sha256"] == sha(binary(work)),
        "changed volume experiment",
    )
    return build


def build(base, work, *, source_file=MC, update=candidate):
    require(work.is_relative_to((ROOT / "runs").resolve()), "private build required")
    source = checked(base)
    work.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(base / name, work / name)
    for name in ("src", "examples"):
        shutil.copytree(base / name, work / name)
    require(inventory(work) == source["compiled"], "unexpected source")
    (work / source_file).write_bytes(update((base / source_file).read_bytes()))
    subprocess.run(
        [
            "cargo",
            "build",
            "--locked",
            "--offline",
            "--release",
            "--example",
            "c01_methods",
        ],
        cwd=work,
        env=dict(os.environ, CARGO_TARGET_DIR=str(work / "target")),
        check=True,
    )
    save(
        work / "build.json",
        {
            "control": sha(HERE / "current.json"),
            "compiled": inventory(work),
            "driver_sha256": sha(binary(work)),
        },
    )
    verify(base, work, source_file=source_file, update=update)


def solve(base, work, n, *, validate=verify):
    validate(base, work)
    case = path_case("original", n, refine_local=True)
    reference = level_dir(base, "original", n, True)
    require(read(reference / "input.json") == case, "wrong path")
    trial = level_dir(work, "original", n, True)
    run_case(work, trial, case)
    validate(base, work)
    print(n, read(trial / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--level", type=int, choices=LEVELS)
    args = p.parse_args()
    base, work = args.base.resolve(), args.work.resolve()
    if args.level is None:
        build(base, work)
    else:
        solve(base, work, args.level)
