"""Run C-01 with a uniform lower bound of 32 contact-law pieces.

Only the private copy has a smaller attempt limit and detailed driver logs.
The solver itself supports the two input options without a patch.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P2 = HERE.with_name("2026-11-25-remaining5-p2")
P3 = HERE.with_name("2026-11-25-remaining-p3")
P4 = HERE.with_name("2026-11-25-remaining-p4")
sys.path.insert(0, str(P2))
from c01_native import Fields

LEVELS = (256, 512, 1024)
ROUTES = ("original", "alternate")
CAP = 1787
PIECES = 32
DRIVER = "examples/c01_methods.rs"
STAGES = "src/stages.rs"
MESH = ROOT / "examples/joint-water-column-tet10-mesh.json"
GROUND = ROOT / "examples/ground-joint-water-mc.json"
LOG = """        for a in &attempts {
            let path = a.joint_path_error.as_ref().map(|e| json!({
                "slip":e.maximum_slip_error_m,"slip_budget":e.slip_budget_m,
                "work":e.maximum_dissipation_error_kpa_m,"work_budget":e.dissipation_budget_kpa_m,
                "rebalance":e.endpoint_rebalance_from,"event":e.friction_event_target,
                "midpoint":e.midpoint_progress,"rejected":e.reject
            }));
            eprintln!("{}",json!({"stage":name,"from":a.progress_from,"to":a.progress_to,
                "accepted":a.accepted,"reason":a.reason,"residual":a.relative_force_residual,
                "rolled_back":a.committed_state_unchanged_on_rejection,"path":path}));
        }
"""


def require(cond, message):
    if not cond:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        print(json.dumps(value, indent=2, allow_nan=False), file=stream)


def binary(work):
    return (
        work
        / "target/release/examples"
        / ("c01_methods.exe" if os.name == "nt" else "c01_methods")
    )


def copy_inputs(work, source_tree=ROOT):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build in runs/ required",
    )
    work.mkdir(parents=True)
    for name in ["Cargo.lock", "Cargo.toml", "rust-toolchain.toml"]:
        shutil.copyfile(source_tree / name, work / name)
    shutil.copytree(source_tree / "src", work / "src")
    shutil.copytree(source_tree / "examples/c01_methods", work / "examples/c01_methods")
    code = (source_tree / STAGES).read_text(encoding="utf-8")
    for key in [
        "settings.attempt_budget_policy.stage_limit(model.mesh)?",
        "case.settings.attempt_budget_policy.stage_limit(mesh)?",
    ]:
        require(code.count(key) == 1, "attempt limit location")
        code = code.replace(key, key + f".min({CAP})")
    (work / STAGES).write_text(code, encoding="utf-8", newline="\n")
    code = (source_tree / DRIVER).read_text(encoding="utf-8")
    key = "        groups.push(summary);"
    require(code.count(key) == 1, "driver changed")
    (work / DRIVER).write_text(
        code.replace(key, LOG + key), encoding="utf-8", newline="\n"
    )


def prepare(work, source_tree=ROOT):
    copy_inputs(work, source_tree)
    executable = binary(work)
    inputs = [
        STAGES,
        DRIVER,
        "src/joints.rs",
        "src/joint_law.rs",
        "src/stages_joint_path_error.rs",
        "src/joint_semismooth.rs",
    ]
    source = {f: sha(source_tree / f) for f in inputs}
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
    save(
        work / "build.json",
        dict(
            original=source,
            compiled={f: sha(work / f) for f in inputs},
            driver_sha256=sha(executable),
            cap=CAP,
            pieces=PIECES,
        ),
    )


def original(route, n):
    return (
        P4 / f"c01/original{n}-input.json"
        if route == "original"
        else P3 / f"c01/fixed/case-{n}.json"
    )


def path_case(route, n, *, refine_local=False):
    require(route in ROUTES and n in LEVELS, "unplanned path")
    case = read(original(route, n))
    c = case["joint_system"]["global_step_control"]["path_error"]
    require(
        c["minimum_contact_substeps"] == 4
        and c.pop("contact_history_bisection") is True,
        "baseline",
    )
    require(
        c["slip_scale_m"] / n**2 == 1e-4 / 1024**2
        and c["dissipation_scale_kpa_m"] == 0.01,
        "budget",
    )
    c["minimum_contact_substeps"] = n // 32 if refine_local else PIECES
    return case


def level_dir(work, route, n, refine_local):
    # The finest input is identical. Share it rather than solving it twice.
    prefix = "refined-" if refine_local and n != 1024 else ""
    return work / f"{prefix}{route}{n}"


def run(work, route, n, *, refine_local=False):
    require(not (refine_local and n == 1024), "reuse the unchanged N1024 result")
    folder = level_dir(work, route, n, refine_local)
    run_case(work, folder, path_case(route, n, refine_local=refine_local))
    print(route, n, read(folder / "result.json")["complete"], flush=True)


def run_case(work, folder, case):
    driver = binary(work)
    require(sha(driver) == read(work / "build.json")["driver_sha256"], "binary changed")
    folder.mkdir()
    save(folder / "input.json", case)
    save(
        folder / "options.json",
        dict(
            full_field_grid=256, dissipation_history=str(folder / "dissipation.jsonl")
        ),
    )
    command = [
        driver,
        MESH,
        GROUND,
        folder / "input.json",
        folder / "result.json",
        "--methods",
        folder / "options.json",
    ]
    with (
        Fields(folder / "fields", 256, "native") as fields,
        (folder / "trace.jsonl").open("xb") as log,
        subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log) as proc,
    ):
        try:
            for line in proc.stdout:
                fields.native(*json.loads(line))
        except BaseException:
            proc.kill()
            raise
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    require(
        sha(driver) == read(work / "build.json")["driver_sha256"],
        "binary changed during solve",
    )


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--route", choices=ROUTES)
    cli.add_argument("--level", type=int, choices=LEVELS)
    cli.add_argument(
        "--refine-local",
        action="store_true",
        help="joint refinement of outer steps and local contact path",
    )
    cli.add_argument(
        "--source", type=Path, help="optional solver source for private build"
    )
    args = cli.parse_args()
    if args.source and (args.route or args.level):
        cli.error("--source only applies to a new build")
    if args.route and args.level:
        run(args.work.resolve(), args.route, args.level, refine_local=args.refine_local)
    elif args.route or args.level or args.refine_local:
        cli.error("--route and --level go together")
    else:
        prepare(args.work.resolve(), (args.source or ROOT).resolve())
