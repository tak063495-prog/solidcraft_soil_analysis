"""Run and compare Tri6 contact quadratures on three checked-in inputs."""

import argparse
import json
import hashlib
import subprocess
import sys
from pathlib import Path

from restart import load, sha, require, without_clock

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NAMES = {
    "wet": [
        "symmetric-24",
        "legacy-4",
        "symmetric-4",
        "symmetric-6",
        "duffy-8",
        "symmetric-8",
        "duffy-12",
        "symmetric-12",
        "duffy-16",
        "symmetric-16",
        "duffy-24",
    ],
    "tip": ["symmetric-4", "legacy-4"],
    "partial": ["symmetric-4", "legacy-4"],
}


def inputs(group):
    root = ROOT / "examples"
    if group == "partial":
        root = HERE.with_name("2026-12-12-joint-review") / "partial-face-rebirth"
        names = ("mesh", "ground", "case")
    elif group == "wet":
        names = (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    elif group == "tip":
        names = (
            "joint-crack-tip-mesh",
            "ground-joint-crack-tip",
            "stages-joint-crack-tip",
        )
    else:
        raise ValueError(group)
    return [root / (n + ".json") for n in names]


def setting(group, name):
    mesh, ground, source = inputs(group)
    case = load(source)
    kind, order = name.split("-")
    if kind != "legacy":
        case["joint_system"]["contact_quadrature"] = dict(kind=kind, order=int(order))
    return mesh, ground, case


def solve(solver, folder, group, name):
    solve_case(solver, folder, setting(group, name), partial=group == "partial")


def solve_case(solver, folder, inputs, *, partial=False):
    sys.path.insert(0, str(ROOT / "tools"))
    import export_stages, export_joint_review, joint_birth_io, verify_stage_package
    from joint_reference import Surface

    mesh, ground, case = inputs
    folder.mkdir(parents=True, exist_ok=False)
    stages = folder / "stages.json"
    stages.write_text(json.dumps(case, indent=2) + "\n", newline="\n")
    target = folder / "stage-results.json"
    subprocess.run([solver, "solve-stages", mesh, ground, stages, target], check=True)
    run = load(target)
    require(
        run["complete"] and run["provenance"]["solver_binary_sha256"] == sha(solver),
        "invalid result",
    )
    Surface(load(mesh), case["joint_system"], run["joint_integration_points"])
    export_joint_review.export(target, folder / "review.html", mesh, solver)
    dest = folder / "results"
    if partial:
        joint_birth_io.export(mesh, target, dest)
    else:
        export_stages.export(mesh, target, dest)
        verify_stage_package.verify(mesh, ground, target, dest, solver=solver)


def extract(folder, group, name, binary):
    return extract_case(folder, group, name, binary, setting(group, name))


def extract_case(folder, group, name, binary, inputs):
    mesh, ground, case = inputs
    target = folder / "stage-results.json"
    require(load(folder / "stages.json") == case, "source case changed")
    run = load(target)
    require(
        run["complete"] and run["provenance"]["solver_binary_sha256"] == binary,
        "wrong result identity",
    )
    require(
        run["case"]["joint_system"].get("contact_quadrature")
        == case["joint_system"].get("contact_quadrature"),
        "wrong rule",
    )
    stages = len(run["frames"])
    row = {
        "sha256": sha(target),
        "case_sha256": sha(folder / "stages.json"),
        "frames": stages,
        "points": len(run["joint_integration_points"]),
    }
    if group == "partial":
        require(run["schema"].endswith("/15"), "expected lifecycle history")
        for i, frame in enumerate(run["frames"]):
            life = frame["state"]["joints"]["lifecycle"]
            require(
                load(folder / "results" / f"joint-generations-{i:03}.json") == life,
                "archived lifecycle mismatch",
            )
        row["audit"] = "generation roundtrip only"
    else:
        stamp = load(folder / "accepted-stage-run.json")
        require(
            stamp["solver_binary_sha256"] == binary
            and sorted(stamp["inputs_and_results_sha256"].values())
            == sorted([sha(mesh), sha(ground), row["case_sha256"], row["sha256"]]),
            "package mismatch",
        )
        audit = load(folder / "stage-verification.json")
        require(len(audit["frames"]) == stages, "incomplete package check")
        if all(j.get("water") for j in case["joint_system"]["joints"]):
            require(audit["passed"], "failed wet audit")
            key = "relative_force_residual"
            row["maximum_physical_load_component_error_kn"] = audit[
                "maximum_physical_load_component_error_kn"
            ]
            row["maximum_exported_pressure_difference_kpa"] = audit[
                "maximum_exported_pressure_difference_kpa"
            ]
        else:
            key = "independent_force_residual"
            for k in (
                "joint_geometry_force_energy_audit",
                "joint_rigid_support_svd_audit",
                "vtu_roundtrip",
            ):
                require(audit[k] == "passed", "failed dry audit")
        row["audit"] = audit["schema"]
        row["max_force"] = max(x[key] for x in audit["frames"])
        require(0 <= row["max_force"] < 1e-8, "force residual gate")
    del run["provenance"]["solver_binary_sha256"]
    stable = json.dumps(
        without_clock(run), allow_nan=False, sort_keys=True, separators=(",", ":")
    )
    row["stable_sha256"] = hashlib.sha256(stable.encode()).hexdigest()
    print(group, name, row["points"], row["stable_sha256"][:12], flush=True)
    return row


def summarize(folder, solver):
    digest = sha(solver)
    records = {}
    for group, names in NAMES.items():
        for name in names:
            label = group + "-" + name
            records[label] = extract(folder / label, group, name, digest)
    require(sha(solver) == digest, "solver changed")
    return {"solver_sha256": digest, "cases": records}


def check_equal(actual, original):
    require(actual["cases"].keys() == original["cases"].keys(), "incomplete series")
    for label, expected in original["cases"].items():
        for field in ("stable_sha256", "case_sha256", "audit", "frames", "points"):
            require(
                actual["cases"][label][field] == expected[field],
                f"{label}: changed {field}",
            )


if __name__ == "__main__":
    require(__debug__, "Python assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument(
        "--existing",
        action="store_true",
        help="summarize an existing directory without solving",
    )
    cli.add_argument(
        "--reference",
        type=Path,
        help="also require identical computed histories for every case",
    )
    args = cli.parse_args()
    folder = args.folder.resolve()
    solver = args.solver.resolve()
    if not args.existing:
        folder.mkdir(parents=True, exist_ok=False)
        for group, names in NAMES.items():
            for name in names:
                solve(solver, folder / (group + "-" + name), group, name)
    data = summarize(folder, solver)
    if args.reference:
        check_equal(data, load(args.reference))
    with (folder / "series.json").open("x", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
