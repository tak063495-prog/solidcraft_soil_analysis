"""Reassemble and export the unobserved controls, separately from forecasting."""

import argparse
import shutil
import sys
from pathlib import Path

from paths import GROUND, MESH, ROOT, ROUTES, load, require, sha, write

sys.path.insert(0, str(ROOT / "tools"))
import export_stages
import verify_stage_package


def audit(work, route, folder, result, solver):
    source = work / route
    folder.mkdir()
    output = folder / "stage-results.json"
    shutil.copyfile(source / "case.json", folder / "stages.json")
    shutil.copyfile(source / "control.json", output)
    require(sha(output) == result["control_sha256"], "control identity")
    raw = load(output)
    actual = raw["frames"][-1]["state"]["boundary_factor"]
    requested = raw["case"]["stages"][-1]["target_factor"]
    if actual != requested:
        return {
            "passed": False,
            "control_sha256": sha(output),
            "reason": "endpoint differs from prescribed boundary_factor",
            "requested": requested,
            "actual": actual,
        }
    return check(folder, solver)


def check(folder, solver):
    output = folder / "stage-results.json"
    exports = folder / "results"
    export_stages.export(MESH, output, exports)
    verify_stage_package.verify(MESH, GROUND, output, exports, solver=solver)
    checked = load(folder / "stage-verification.json")
    stamp = load(folder / "accepted-stage-run.json")
    require(
        checked["passed"] and len(checked["frames"]) == len(load(output)["frames"]),
        "missing frames",
    )
    require(
        sorted(stamp["inputs_and_results_sha256"].values())
        == sorted(sha(p) for p in (MESH, GROUND, folder / "stages.json", output)),
        "wrong acceptance",
    )
    residual = max(f["relative_force_residual"] for f in checked["frames"])
    require(residual < 1e-8, "independent force residual")
    return {
        "passed": True,
        "control_sha256": sha(output),
        "checked_frames": checked["frames"],
        "maximum_physical_load_component_error_kn": checked[
            "maximum_physical_load_component_error_kn"
        ],
        "maximum_exported_pressure_difference_kpa": checked[
            "maximum_exported_pressure_difference_kpa"
        ],
        "maximum_relative_force_residual": residual,
        "scope": checked["scope"],
    }


if __name__ == "__main__":
    require(__debug__, "run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("summary", "work", "solver", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    results = load(args.summary)
    require(results["solver"] == sha(args.solver), "solver mismatch")
    args.output.mkdir(parents=True, exist_ok=False)
    cases = {
        name: audit(
            args.work.resolve(),
            name,
            args.output / name,
            results["routes"][name],
            args.solver.resolve(),
        )
        for name in ROUTES
    }
    write(args.output / "mechanics.json", cases)
