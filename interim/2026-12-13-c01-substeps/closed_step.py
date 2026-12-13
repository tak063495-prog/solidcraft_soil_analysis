"""Test a post-reclosure step cap on a private copy of the 100 recorded build files."""

import argparse
import json
import os
import subprocess
from pathlib import Path

from fixed_transfer import case
from route_report import HASHES, PATHS, bundle, source
from uniform import (
    CAP,
    GROUND,
    HERE,
    LEVELS,
    MESH,
    ROOT,
    STAGES,
    binary,
    original,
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


ACCEPTED = """                                        trial_settings.minimum_increment,
                                    )
                                });
                    }
                    attempts.push(Attempt {
                        joint_path_error,"""
EXTRA = """                        if stage.name() == "recontact" && progress < 1. {
                            if let Some(a) = joint_path_error.as_ref() {
                                let closed = [&a.old_status, &a.midpoint_status, &a.fine_status]
                                    .iter().all(|row| row.len() == 32 && row.iter().all(|s|
                                        *s != crate::joint_law::Status::Open));
                                let slip = 4. * (a.maximum_slip_error_m / a.slip_budget_m);
                                let work = a.maximum_dissipation_error_kpa_m
                                    / a.dissipation_budget_kpa_m;
                                if closed && slip > work {
                                    let base = a.base_increment;
                                    let boundary = crate::joints::GlobalStepControl::next(
                                        progress, base, base);
                                    let remaining = boundary - progress;
                                    let desired = 0.9 * a.actual_increment / slip.sqrt();
                                    let pieces = (remaining / desired).round().max(1.);
                                    increment = increment.min(
                                        (remaining / pieces).max(trial_settings.minimum_increment));
                                }
                            }
                        }
"""


def change(raw, *, weighted=False):
    text = raw.decode("utf8")
    require(text.count(NEEDLE) == 1, "different trial selector")
    if weighted:
        require(text.count(ACCEPTED) == 1, "different accepted proposal")
        stop = REPLACE.split("            count += 1;", 1)[0]
        after = ACCEPTED.replace(
            "                    }\n", EXTRA + "                    }\n", 1
        )
        return (
            text.replace(NEEDLE, stop + NEEDLE).replace(ACCEPTED, after).encode("utf8")
        )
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


def copy_source(parent, work, *, weighted=False):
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
            f.write(change(data, weighted=weighted) if name == STAGES else data)


def identity(parent, work, *, weighted=False):
    build = base(parent)
    hashes = {name: sha(work / name) for name in build["compiled"]}
    require(
        [k for k, h in hashes.items() if h != build["compiled"][k]] == [STAGES]
        and (work / STAGES).read_bytes()
        == change((parent / STAGES).read_bytes(), weighted=weighted),
        "unexpected source diff",
    )
    return {
        **build,
        "source": MANIFEST,
        "compiled": hashes,
        "driver_sha256": sha(binary(work)),
        **({"proposal": "slip-weight-4"} if weighted else {}),
    }


def prepare(parent, work, *, weighted=False):
    copy_source(parent, work, weighted=weighted)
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
    save(work / "build.json", identity(parent, work, weighted=weighted))


def study_files(parent, work, n, route, *, weighted):
    require(
        n in LEVELS and route in PATHS and (weighted or route == "original"),
        "unsupported level or route",
    )
    baseline = HERE / PATHS[route][0]
    require(sha(baseline) == HASHES[route], "different reference report")
    report = read(baseline)
    earlier = report["levels"][str(n)]
    require(
        report["driver_sha256"] == read(parent / "build.json")["driver_sha256"],
        "different reference solver",
    )
    path = source(parent, route, n)
    raw = bundle()[f"{route}-n{n}.json"]
    reference = original("alternate" if route == "alternate" else "original", n)
    require(
        sha(reference) == earlier["source_sha256"]
        and sha(path / "input.json") == earlier["input_sha256"]
        and (path / "input.json").read_bytes() == raw,
        "changed reference inputs",
    )
    config = json.loads(raw)
    if route in ("original", "alternate"):
        require(config == case(route, n), "different path")
    name = f"closed-{n}" if route == "original" else f"weighted-{route}-{n}"
    return path, work / name, config, reference, earlier


def solve(parent, work, n, *, weighted=False, route="original"):
    build = identity(parent, work, weighted=weighted)
    require(read(work / "build.json") == build, "modified study build")
    stop = work / "stop"
    require(not stop.exists(), "stop requested")
    old, target, expected, _, _ = study_files(parent, work, n, route, weighted=weighted)
    os.environ[SETTING] = str(stop.resolve())
    try:
        run_case(work, target, expected)
    finally:
        os.environ.pop(SETTING, None)
    require(
        sha(target / "input.json") == sha(old / "input.json")
        and identity(parent, work, weighted=weighted) == build,
        "different build or input",
    )
    print(n, read(target / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--route", choices=PATHS, default="original")
    cli.add_argument(
        "--weighted",
        action="store_true",
        help="change only post-acceptance slip proposals in full contact",
    )
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true")
    mode.add_argument("--level", type=int, choices=LEVELS)
    args = cli.parse_args()
    if args.prepare:
        require(args.route == "original", "one shared build for all routes")
        prepare(args.parent, args.work, weighted=args.weighted)
    else:
        solve(
            args.parent, args.work, args.level, weighted=args.weighted, route=args.route
        )
