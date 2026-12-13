"""Test a post-reclosure step cap on a private copy of the 100 recorded build files."""

import argparse
import os
import subprocess
from pathlib import Path

from fixed_transfer import case, folder
from route_report import HASHES, PATHS
from uniform import (
    CAP,
    GROUND,
    HERE,
    LEVELS,
    MESH,
    ROOT,
    STAGES,
    binary,
    read,
    require,
    run_case,
    save,
    sha,
)

MANIFEST = "317cb9e3d1489e1da87faaaec06a888ebf0ae0f8bd699108370b939a962a8501"
SETTING = "SCSA_C01_CLOSED_STOP"
NEEDLE = """            count += 1;
            let next = if matches!(stage, Stage::ResetDisplay { .. }) {
                1.
            } else if global_control.is_some() {
                crate::joints::GlobalStepControl::next(
                    progress,
                    increment,
                    stage.step(&case.settings),
                )"""
REPLACE = """            if std::env::var_os("SCSA_C01_CLOSED_STOP")
                .is_some_and(|path| std::path::Path::new(&path).exists())
            {
                failure = Some("closed-step study interrupted".into());
                break;
            }
            count += 1;
            let next = if matches!(stage, Stage::ResetDisplay { .. }) {
                1.
            } else if global_control.is_some() {
                let step = stage.step(&case.settings);
                let cap = stage.name() == "recontact"
                    && committed.joints.as_ref().is_some_and(|s| {
                        s.points.len() == 32
                            && s.points.iter().all(|p| p.status != crate::joint_law::Status::Open)
                    });
                crate::joints::GlobalStepControl::next(
                    progress,
                    if cap { increment.min(step * 0.25) } else { increment },
                    step,
                )"""


def change(raw):
    text = raw.decode("utf8")
    require(text.count(NEEDLE) == 1, "different trial selector")
    return text.replace(NEEDLE, REPLACE).encode("utf8")


def base(parent):
    manifest = parent / "build.json"
    require(sha(manifest) == MANIFEST, "different control manifest")
    build = read(manifest)
    require(
        len(build["compiled"]) == 100
        and build["cap"] == CAP
        and sha(binary(parent)) == build["driver_sha256"]
        and sha(MESH) == build["mesh_sha256"]
        and sha(GROUND) == build["ground_sha256"],
        "different control build",
    )
    for name, h in build["compiled"].items():
        require(sha(parent / name) == h, "changed control: " + name)
    old = HERE / PATHS["original"][0]
    require(
        sha(old) == HASHES["original"]
        and read(old)["driver_sha256"] == build["driver_sha256"],
        "different control report",
    )
    return build


def copy_source(parent, work):
    build = base(parent)
    require(
        work.resolve().is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "use a new location in runs",
    )
    work.mkdir(parents=True)
    for name in build["compiled"]:
        target = work / name
        target.parent.mkdir(parents=True, exist_ok=True)
        data = (parent / name).read_bytes()
        with target.open("xb") as f:
            f.write(change(data) if name == STAGES else data)


def identity(parent, work):
    build = base(parent)
    hashes = {name: sha(work / name) for name in build["compiled"]}
    require(
        [k for k, h in hashes.items() if h != build["compiled"][k]] == [STAGES]
        and (work / STAGES).read_bytes() == change((parent / STAGES).read_bytes()),
        "unexpected source diff",
    )
    return {
        **build,
        "source": MANIFEST,
        "compiled": hashes,
        "driver_sha256": sha(binary(work)),
    }


def prepare(parent, work):
    copy_source(parent, work)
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
        cwd=work,
        check=True,
    )
    save(work / "build.json", identity(parent, work))


def solve(parent, work, n):
    build = identity(parent, work)
    require(read(work / "build.json") == build, "modified study build")
    stop = work / "stop"
    require(not stop.exists(), "stop requested")
    require(n in LEVELS, "unsupported level")
    old = folder(parent, "original", n)
    target = work / f"closed-{n}"
    expected = case("original", n)
    report = read(HERE / PATHS["original"][0])
    require(
        sha(old / "input.json") == report["levels"][str(n)]["input_sha256"]
        and read(old / "input.json") == expected,
        "changed control case",
    )
    os.environ[SETTING] = str(stop.resolve())
    try:
        run_case(work, target, expected)
    finally:
        os.environ.pop(SETTING, None)
    require(
        sha(target / "input.json") == sha(old / "input.json")
        and identity(parent, work) == build,
        "different build or input",
    )
    print(n, read(target / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("work", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true")
    mode.add_argument("--level", type=int, choices=LEVELS)
    args = cli.parse_args()
    if args.prepare:
        prepare(args.parent, args.work)
    else:
        solve(args.parent, args.work, args.level)
