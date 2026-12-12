"""Retain a failed 4,800-element initialization without sampling a partial load."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from audit_level import comparison, distinct_inputs, sha, REFERENCE

LEVEL = "xy2-ny1"
H9 = "diagnostic-xy2-h9"


def check_inputs(folder, h9):
    base = distinct_inputs(folder, LEVEL)
    sub = folder / (H9 if h9 else LEVEL)
    names = (
        "case.json",
        "mesh.json",
        "ground.json",
        "reference-map.json",
        "parent-quads.json",
    )
    for name in names:
        expected = (folder / LEVEL / name).read_bytes()
        if h9 and name == "case.json":
            token = b'"tangent_perturbation": 1e-07'
            if expected.count(token) != 1:
                raise ValueError("unexpected baseline tangent setting")
            expected = expected.replace(token, b'"tangent_perturbation": 1e-09')
        if expected != (sub / name).read_bytes():
            raise ValueError("unexpected diagnostic change: " + name)
    return sub, base, {name: sha(sub / name) for name in names}


def reason(s):
    if s.startswith("GMRES iteration limit "):
        return "gmres"
    if "Newton iteration limit;" in s:
        return "newton"
    return "other"


def check_path(rows, settings):
    progress = 0.0
    step = settings["initial_increment"]
    minimum = settings["minimum_increment"]
    counts = {"accepted": 0, "gmres": 0, "newton": 0, "other": 0}
    for r in rows:
        target = min(1.0, progress + step)
        if (
            r["stage"] != "geostatic_equilibration"
            or r["progress_from"] != progress
            or r["progress_to"] != target
            or step < minimum
            or target <= progress
        ):
            raise ValueError("unexpected geostatic progress")
        if r["accepted"] is True:
            if (
                r["reason"] != "converged_material_force"
                or not 0
                <= r["relative_force_residual"]
                <= settings["relative_force_tolerance"]
                or not 0
                <= r["newton_iterations"]
                <= settings["maximum_newton_iterations"]
            ):
                raise ValueError("unexpected accepted step")
            counts["accepted"] += 1
            progress = target
        elif (
            r["accepted"] is False
            and r["committed_state_unchanged_on_rejection"] is True
        ):
            counts[reason(r["reason"])] += 1
            step *= 0.5
        else:
            raise ValueError("unverified rejection")
    if (
        step >= minimum
        or not rows
        or progress >= 1
        or rows[-1]["accepted"] is not False
    ):
        raise ValueError("not an exhausted cutback")
    return progress, step, counts


def diagnose(folder, solver, h9):
    sub, base, files = check_inputs(folder, h9)
    solver_hash = sha(solver)
    files["result.json"] = sha(sub / "result.json")
    with tempfile.TemporaryDirectory() as d:
        ident = Path(d) / "mesh.json"
        subprocess.run([solver, "mesh-identity", sub / "mesh.json", ident], check=True)
        typed = comparison.read(ident)
        if typed["schema"] != "soil-fem-mesh-identity/1":
            raise ValueError("unexpected typed mesh")
        mesh_hash = typed["mesh_sha256"]
        del typed
    run = comparison.read(sub / "result.json")
    ground = comparison.read(sub / "ground.json")
    case = comparison.read(sub / "case.json")
    geo = run["geostatic"]
    if (
        run["schema"] != "soil-fem-stage-result/4"
        or run["complete"] is not False
        or run["frames"] != []
        or run["attempts"] != []
        or geo["complete"] is not False
        or run["last_committed"] != geo["last_committed"]
        or run["provenance"]["solver_binary_sha256"] != solver_hash
        or run["provenance"]["mesh_sha256"] != mesh_hash
        or not comparison.contains_input(run["ground"], ground)
        or not comparison.contains_input(run["case"], case)
        or geo["final_relative_physical_force_residual"] is not None
    ):
        raise ValueError("expected incomplete geostatic state with matching provenance")
    keys = (
        "stage",
        "progress_from",
        "progress_to",
        "accepted",
        "reason",
        "newton_iterations",
        "relative_force_residual",
        "committed_state_unchanged_on_rejection",
    )
    rows = [{k: r[k] for k in keys} for r in geo["attempts"]]
    progress, step, counts = check_path(rows, case["settings"])
    message = "geostatic cutback exhausted: " + rows[-1]["reason"]
    if (
        progress != geo["progress"]
        or progress != geo["last_committed"]["stage_progress"]
        or step != geo["next_increment"]
        or geo["failure_reason"] != message
        or run["failure_reason"] != message
    ):
        raise ValueError("last committed progress or failure changed")
    check_inputs(folder, h9)
    if (
        any(sha(sub / name) != digest for name, digest in files.items())
        or sha(solver) != solver_hash
    ):
        raise ValueError("input or result changed during audit")
    return dict(
        schema="griffiths-incomplete-geostatic/1",
        **(comparison.base_report(REFERENCE) | {"comparison_measured": False}),
        folder=sub.name,
        original_level=not h9,
        elements=base["elements"],
        nodes=base["nodes"],
        files_sha256=files,
        provenance=run["provenance"],
        settings=case["settings"],
        progress=progress,
        next_increment=step,
        complete=False,
        displacement_sample_relative_L2_per_depth=None,
        five_percent_verdict="indeterminate",
        continuum_verdict="indeterminate",
        failure_reason=message,
        counts=counts,
        attempts=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--h9", action="store_true")
    args = parser.parse_args()
    data = diagnose(args.folder, args.solver.resolve(), args.h9)
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
    print(data["progress"], data["counts"])
