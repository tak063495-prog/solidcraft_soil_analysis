"""Compare both N16 CLI variants to both sets of refined stage endpoints."""

import argparse
from pathlib import Path

import numpy as np
from assess import GRID, STAGES
from current_audit import replay
from opt_in import demo
from uniform import HERE, LEVELS, level_dir, path_case, read, require, save, sha

FIELDS = {
    "plastic_slip": "plastic_slip_m",
    "accumulated": "accumulated_plastic_slip_m",
    "plastic_dissipation": "plastic_dissipation_kpa_m",
}


def check_inputs(fine):
    base = demo(False)
    for constraint in base["boundary"]["constraints"]:
        constraint.update(gradient=[0.0, 0.0, 0.0], reference_point_m=[0.0, 0.0, 0.0])
    base["boundary"].update(nodal_loads=[], surface_loads=[])
    base["settings"]["attempt_budget_policy"] = "mesh_proportional"
    for k in ("initial_increment", "minimum_increment"):
        base["settings"][k] = fine["settings"][k]
    for stage in base["stages"]:
        stage["initial_increment"] = fine["settings"]["initial_increment"]
    ctl = base["joint_system"]["global_step_control"]["path_error"]
    n = 1 / fine["settings"]["initial_increment"]
    ctl["minimum_contact_substeps"] = int(n / 32)
    ctl["slip_scale_m"] = 1e-4 * (n / 1024) ** 2
    require(base == fine, "other changes from N16")


def snapshots(work, receipt, key):
    path = work / ("demo-" + key) / "stage-results.json"
    require(
        sha(path) == receipt["jobs"][key]["result_sha256"], "different N16 calculation"
    )
    frames = read(path)["frames"]
    require(
        [f["name"] for f in frames] == ["initial_equilibrated", *STAGES[1:]], "stages"
    )
    states = [f["state"] for f in frames]
    return {
        "u": np.asarray([s["displacement_m"] for s in states]),
        **{
            name: np.asarray(
                [[p[field] for p in s["joints"]["points"]] for s in states]
            )
            for name, field in FIELDS.items()
        },
    }


def distances(history, samples):
    out = {}
    for name in ("u", *FIELDS):
        target = history.grid(name, GRID)[GRID - 1 :: GRID]
        out[name] = {}
        for key, arrays in samples.items():
            a = arrays[name]
            require(
                a.shape == target.shape
                and np.isfinite(a).all()
                and np.isfinite(target).all(),
                "invalid field",
            )
            diff = np.abs(a - target).reshape(len(STAGES), -1)
            out[name][key] = {
                "by_stage": dict(zip(STAGES, diff.max(axis=1).tolist(), strict=True)),
                "peak": float(diff.max()),
                "rms": float(np.sqrt(np.mean(diff**2))),
            }
    return out


def compare(work, old, new):
    receipt = HERE / "opt-comparison.json"
    samples = {k: snapshots(work, read(receipt), k) for k in ("off", "on")}
    results = {}
    for key, folder, name in (("prior", old, "refined"), ("current", new, "current")):
        report = HERE / (name + ".json")
        require(sha(folder / "refined.json") == sha(report), "unmatched reference")
        levels = {}
        for n in LEVELS:
            job = level_dir(folder, "original", n, True)
            entry = read(report)["routes"]["original"]["levels"][str(n)]
            case = path_case("original", n, refine_local=True)
            require(
                read(job / "input.json") == case
                and sha(job / "input.json") == entry["input_sha256"],
                "wrong fine job",
            )
            check_inputs(case)
            levels[str(n)] = distances(replay(job, entry), samples)
        results[key] = {"reference_sha256": sha(report), "levels": levels}
    return {"receipt_sha256": sha(receipt), "comparisons": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("prior", type=Path)
    parser.add_argument("current", type=Path)
    args = parser.parse_args()
    save(args.work / "distances.json", compare(args.work, args.prior, args.current))
