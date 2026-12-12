"""Build a separate experimental CLI with a runtime reclosure switch."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from current_root import REVISION, inventory, pinned_inputs
from uniform import HERE, ROOT, read, require, save, sha

PATCH = HERE / "reclosure.patch"
TEST = HERE / "joint_reclosure.rs"
CHANGES = {"src/joints_global_step.rs", "src/joints_friction_event.rs"}
CLI = "target/release/soil-fem-3d" + (".exe" if os.name == "nt" else "")


def demo(enabled):
    case = read(ROOT / "examples/stages-joint-water-cycle.json")
    case["settings"]["initial_increment"] = 1 / 16
    case["settings"]["minimum_increment"] = 1 / (16 * 65536)
    case["verification_reject_once_stages"] = []
    for stage in case["stages"]:
        require(stage["kind"] == "boundary", "unexpected stage")
        stage["initial_increment"] = 1 / 16
    joints = case["joint_system"]
    joints["maximum_increment_m"] = 5e-5
    path = {
        "slip_scale_m": 1e-4,
        "dissipation_scale_kpa_m": 1e-2,
        "minimum_contact_substeps": 4,
        "event_proposal": True,
        "reequilibrate_endpoints": True,
        "semismooth_contact": True,
        "localize_friction_events": True,
        "resolve_slip_path": True,
    }
    if enabled:
        path["predict_reclosure"] = True
    joints["global_step_control"] = {"path_error": path}
    return case


def test_inputs(work):
    # The library also replays linear solves and checks archived negative cases.
    linear = "tests/fixtures/linear-refinement"
    shutil.copytree(ROOT / linear, work / linear)
    slope = "interim/2026-10-30-Root635-CI-and-refinement-controls/slope"
    for name in [
        "interim/2026-11-22-impl-linear-solver/refined-terminal.jsonl",
        "interim/2026-10-30-Root635-full-audits-slope-reference/slope/coarse-field-FAILED.json",
        "interim/2026-10-30-async-UI-and-independent-SRM-bound/slope/material-half1200/field-acceptance-FAILED.json",
        *(
            f"{slope}/{tag}/field-acceptance-FAILED.json"
            for tag in ("xy1-ny1", "xy1-ny2", "xy1-ny1-global64")
        ),
    ]:
        (work / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, work / name)


def assemble(work):
    work = work.resolve()
    runs = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(runs)
        and work != runs
        and runs.is_relative_to(ROOT)
        and not os.environ.get("CARGO_TARGET_DIR"),
        "a new private build under runs/ with the default target directory is required",
    )
    files = ["Cargo.toml", "Cargo.lock", "rust-toolchain.toml"]
    subprocess.run(
        ["git", "diff", "--quiet", REVISION, "--", *files, "examples", "tests"],
        cwd=ROOT,
        check=True,
    )
    work.mkdir(parents=True)
    for name in files:
        shutil.copyfile(ROOT / name, work / name)
    with pinned_inputs() as reference:
        shutil.copytree(reference / "src", work / "src")
    for folder, pattern in [("examples", "*.json"), ("tests", "joint*.rs")]:
        (work / folder).mkdir()
        for src in sorted((ROOT / folder).glob(pattern)):
            shutil.copyfile(src, work / folder / src.name)
    require(not (work / "tests" / TEST.name).exists(), "name conflict")
    shutil.copyfile(TEST, work / "tests" / TEST.name)
    test_inputs(work)
    before = inventory(work)
    subprocess.run(
        [
            "git",
            "apply",
            "--directory=" + work.relative_to(ROOT).as_posix(),
            str(PATCH),
        ],
        cwd=ROOT,
        check=True,
    )
    after = inventory(work)
    require(
        before.keys() == after.keys()
        and {name for name in before if before[name] != after[name]} == CHANGES,
        "unexpected changes",
    )
    for enabled, name in [(True, "on"), (False, "off")]:
        save(work / (name + ".json"), demo(enabled))
    return after


def build(work):
    sources = assemble(work)
    subprocess.run(["cargo", "fmt", "--all", "--check"], cwd=work, check=True)
    options = ["--release", "--locked", "--offline"]
    subprocess.run(
        ["cargo", "build", *options, "--bin", "soil-fem-3d"], cwd=work, check=True
    )
    subprocess.run(
        ["cargo", "test", *options, "--lib", "--tests"], cwd=work, check=True
    )
    require(inventory(work) == sources, "sources changed during build")
    save(
        work / "cli.json",
        {
            "revision": REVISION,
            "patch_sha256": sha(PATCH),
            "test_sha256": sha(TEST),
            "sources": sources,
            "solver_sha256": sha(work / CLI),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    build(args.work.resolve())
