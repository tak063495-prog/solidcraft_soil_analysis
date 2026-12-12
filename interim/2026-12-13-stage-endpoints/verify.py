"""Compare the same wet load paths before and after exact endpoint interpolation."""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.with_name("2026-12-13-closed-forecast")))
from paths import GROUND, MESH, ROOT, ROUTES, load, make, require, sha, write
from score import stable
from mechanics import check
from fem_reference import normalize_stage_case

TARGETS = {
    "boundary": ("target_factor", "boundary_factor"),
    "pressure": ("target_pressure_kpa", "surface_pressure_kpa"),
    "hydrostatic_water": ("target_level_m", "hydrostatic_water_level_m"),
}
CASES = {"fixed": 20, "decimal": 50, "oblique": 1296, "opening": 1869}


def prescribed(name):
    if name in ROUTES:
        return make(name)[0]
    case = load(ROOT / "examples/stages-joint-water-cycle.json")
    case["verification_reject_once_stages"] = []
    case["settings"]["initial_increment"] = {"fixed": 0.25, "decimal": 0.1}[name]
    case["stages"] = [
        {"kind": "boundary", "name": "prime", "target_factor": -0.1},
        {"kind": "boundary", "name": "reversal", "target_factor": 0.04},
        {"kind": "pressure", "name": "high", "target_pressure_kpa": 20},
        {"kind": "pressure", "name": "residual", "target_pressure_kpa": 0.04},
        {"kind": "hydrostatic_water", "name": "lower", "target_level_m": 0.04},
    ]
    return case


def schedule(attempts):
    return [
        (a["stage"], a["progress_from"], a["progress_to"], a["accepted"], a["reason"])
        for a in attempts
    ]


def changes(name, old, new):
    """Check every proposal, allowing only the known one-ULP step correction."""
    left, right = schedule(old), schedule(new)
    require(len(left) == len(right) == CASES[name], "trial count")
    changed = []
    for i, (a, b) in enumerate(zip(left, right, strict=True)):
        if a == b:
            continue
        require(
            name == "decimal"
            and a[2] == 0.9999999999999999
            and b[2] == 1.0
            and b[3]
            and a[:2] == b[:2]
            and a[3:] == b[3:],
            "unexpected proposal change",
        )
        changed.append(i + 1)
    require(
        changed == ([10, 20, 30, 40, 50] if name == "decimal" else []),
        "decimal endpoints",
    )
    return changed


def targets(case, frames):
    """Compare each stage, including values carried into subsequent stages."""
    require(len(frames) == len(case["stages"]) + 1, "missing frame")
    expected = dict(
        stage_progress=1.0,
        boundary_factor=0.0,
        surface_pressure_kpa=0.0,
        hydrostatic_water_level_m=(
            load(GROUND)["initialization"]["water_level_m"]
            if any(s["kind"] == "hydrostatic_water" for s in case["stages"])
            else None
        ),
    )
    errors = []
    for i, (spec, frame) in enumerate(zip(case["stages"], frames[1:], strict=True), 1):
        key, field = TARGETS[spec["kind"]]
        expected[field] = spec[key]
        state = frame["state"]
        require(
            frame["name"] == spec["name"] and state["stage_index"] == i, "wrong stage"
        )
        for k, v in expected.items():
            if state.get(k) != v:
                errors.append(
                    dict(stage=frame["name"], field=k, requested=v, actual=state.get(k))
                )
    return errors


def validate(name, data, exe):
    require(data["complete"] and not data["failure_reason"], "incomplete")
    require(data["provenance"]["solver_binary_sha256"] == sha(exe), "wrong producer")
    case = prescribed(name)
    normalize_stage_case(case)
    require(data["case"] == case, "wrong path")
    require(
        data["last_committed"] == data["frames"][-1]["state"], "wrong committed state"
    )
    return targets(case, data["frames"])


def compare(name, before, after, old_exe, new_exe):
    old, new = load(before), load(after)
    missed = validate(name, old, old_exe)
    require(bool(missed) == (name != "opening"), "unexpected original result")
    require(not validate(name, new, new_exe), "endpoint error")
    require(old["ground"] == new["ground"], "ground changed")
    changed = changes(name, old["attempts"], new["attempts"])

    def maximum(key):
        return float(
            max(
                np.max(np.abs(np.asarray(f["state"][key]) - g["state"][key]))
                for f, g in zip(old["frames"], new["frames"], strict=True)
            )
        )

    return {
        "attempts": len(new["attempts"]),
        "accepted": sum(t["accepted"] for t in new["attempts"]),
        "changed_trial_endpoints": changed,
        "legacy_mismatches": missed,
        "legacy_stable_sha256": stable(old),
        "corrected_stable_sha256": stable(new),
        "legacy_sha256": sha(before),
        "corrected_sha256": sha(after),
        "max_abs_displacement_component_m": maximum("displacement_m"),
        "max_abs_nodal_load_component_kn": maximum("applied_nodal_load_kn"),
    }


def run_one(name, solver, work, captured):
    work.mkdir()
    path = work / "stages.json"
    output = work / "stage-results.json"
    if captured:
        src = captured.with_name(
            "stages.json" if captured.name == "stage-results.json" else "case.json"
        )
        require(load(src) == prescribed(name), "altered input")
        shutil.copyfile(src, path)
        shutil.copyfile(captured, output)
    else:
        write(path, prescribed(name))
        subprocess.run([solver, "solve-stages", MESH, GROUND, path, output], check=True)
    return output


def run(old_exe, new_exe, work, capture, forecast):
    work.mkdir(parents=True, exist_ok=False)
    records = {}
    for name in CASES:
        before = after = None
        if capture:
            before = (
                forecast / name / "control.json"
                if name in ROUTES
                else capture
                / {"fixed": "legacy", "decimal": "decimal-old"}[name]
                / "stage-results.json"
            )
            after = capture / name / "stage-results.json"
        folder = work / name
        folder.mkdir()
        old = run_one(name, old_exe, folder / "previous", before)
        new = run_one(name, new_exe, folder / "corrected", after)
        row = compare(name, old, new, old_exe, new_exe)
        audit = check(new.parent, new_exe)
        require(
            audit["passed"] and audit["control_sha256"] == row["corrected_sha256"],
            "audit mismatch",
        )
        row["audit"] = {k: v for k, v in audit.items() if k.startswith("maximum_")}
        row["audited_frames"] = len(audit["checked_frames"])
        records[name] = row
        print(
            name,
            row["attempts"],
            len(row["legacy_mismatches"]),
            row["audit"],
            flush=True,
        )
    return dict(
        legacy_solver_sha256=sha(old_exe),
        corrected_solver_sha256=sha(new_exe),
        mesh_sha256=sha(MESH),
        ground_sha256=sha(GROUND),
        cases=records,
    )


def regression(actual, baseline):
    for k in ("mesh_sha256", "ground_sha256"):
        require(actual[k] == baseline[k], k)
    require(
        actual["cases"].keys() == baseline["cases"].keys() == CASES.keys(),
        "missing case",
    )
    for name, row in actual["cases"].items():
        expected = baseline["cases"][name]
        for k, v in expected.items():
            if k not in ("legacy_sha256", "corrected_sha256"):
                require(row[k] == v, f"{name} {k} differs")


if __name__ == "__main__":
    require(__debug__, "run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("previous", "corrected", "work"):
        parser.add_argument(key, type=Path)
    parser.add_argument(
        "--capture", nargs=2, type=Path, metavar=("ENDPOINT", "FORECAST")
    )
    args = parser.parse_args()
    report = run(
        args.previous.resolve(),
        args.corrected.resolve(),
        args.work,
        *(args.capture or [None, None]),
    )
    write(args.work / "comparison.json", report)
    baseline = HERE / "comparison.json"
    regression(report, load(baseline))
    print("All four histories match the retained comparison.")
