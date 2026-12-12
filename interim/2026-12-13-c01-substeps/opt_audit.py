"""Verify three small end-to-end stage packages and the opt-out contract."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from opt_in import CLI, PATCH, TEST, demo
from uniform import GROUND, MESH, ROOT, read, require, save, sha


def stable(value):
    """All fields except clocks and the expected executable provenance difference."""

    def normalize(v):
        if isinstance(v, dict):
            return {k: normalize(x) for k, x in v.items() if k != "elapsed_seconds"}
        if isinstance(v, list):
            return [normalize(x) for x in v]
        return v

    obj = normalize(value)
    obj["provenance"].pop("solver_binary_sha256")
    data = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def verify(work, key):
    folder = work / ("demo-" + key)
    enabled = key == "on"
    path = folder / "stage-results.json"
    result = read(path)
    require(result["complete"] and result["geostatic"]["complete"], "not complete")
    require(read(folder / "stages.json") == demo(enabled), "wrong case")
    require(sha(folder / "ground/mesh.json") == sha(MESH), "wrong mesh")
    require(sha(folder / "ground/ground.json") == sha(GROUND), "wrong ground")
    binary = sha((ROOT if key == "prod" else work) / CLI)
    require(
        sha(folder / "solver" / Path(CLI).name)
        == result["provenance"]["solver_binary_sha256"]
        == read(folder / "accepted-stage-run.json")["solver_binary_sha256"]
        == binary,
        "wrong solver",
    )
    files = read(folder / "stage-review.json")["files_sha256"]
    for name in (
        "stage-results.json",
        "stages.json",
        "stage-verification.json",
        "index.html",
        "joint-review.html",
    ):
        require(files[name] == sha(folder / name), "file changed: " + name)
    check = read(folder / "stage-verification.json")
    require(
        check["schema"] == "soil-fem-wet-joint-independent-verification/1"
        and check["passed"] is True,
        "independent verification failed",
    )
    frames = check["frames"]
    require(len(frames) == len(result["frames"]) == 7, "missing stages")
    require(
        [f["name"] for f in frames] == [f["name"] for f in result["frames"]],
        "frame order",
    )
    forces = [f["relative_force_residual"] for f in frames]
    require(
        all(
            0 <= f <= result["case"]["settings"]["relative_force_tolerance"]
            for f in forces
        ),
        "equilibrium",
    )
    attempts = result["geostatic"]["attempts"] + result["attempts"]
    by_stage = {}
    internal = []
    for trial in attempts:
        name = trial["stage"]
        counts = by_stage.setdefault(
            name,
            {
                "attempts": 0,
                "accepted": 0,
                "retried_closings": 0,
                "accepted_closings": 0,
            },
        )
        counts["attempts"] += 1
        e = trial["joint_path_error"]
        require(e["reject"] == (not trial["accepted"]), "acceptance")
        states = list(
            zip(e["old_status"], e["midpoint_status"], e["fine_status"], strict=True)
        )
        closing = {
            i
            for i, (a, b, c) in enumerate(states)
            if (a == "open" and b != "open") or (b == "open" and c != "open")
        }
        if trial["accepted"]:
            require(
                e["maximum_slip_error_m"] <= e["slip_budget_m"]
                and e["maximum_dissipation_error_kpa_m"]
                <= e["dissipation_budget_kpa_m"],
                "path budget",
            )
            residuals = [
                trial["relative_force_residual"],
                e["midpoint_relative_force_residual"],
                e["fine_relative_force_residual"],
            ]
            require(all(0 <= r <= 1e-10 for r in residuals), "endpoint equilibrium")
            internal.extend(residuals)
            counts["accepted"] += 1
            counts["accepted_closings"] += len(closing)
        else:
            require(trial["committed_state_unchanged_on_rejection"], "rollback")
            target = e.get("friction_event_target")
            if target and target[1] in closing:
                require(
                    trial["progress_from"] < target[0] < trial["progress_to"],
                    "bad target",
                )
                counts["retried_closings"] += 1
    require(
        len(by_stage) == len(frames) and by_stage["recontact"]["retried_closings"] > 0,
        "untested reclosure",
    )
    return {
        "solver_sha256": binary,
        "input_sha256": sha(folder / "stages.json"),
        "result_sha256": sha(path),
        "stable_sha256": stable(result),
        "max_independent_force": max(forces),
        "max_internal_force": max(internal),
        "attempts": len(attempts),
        "accepted": sum(x["accepted"] for x in by_stage.values()),
        "by_stage": by_stage,
    }


def differences(left, right):
    def peak(a, b):
        x, y = np.asarray(a), np.asarray(b)
        require(x.shape == y.shape and x.size > 0, "shape mismatch")
        diff = np.abs(x - y)
        require(np.isfinite(diff).all(), "nonfinite difference")
        return float(np.max(diff))

    stages = {}
    for old, new in zip(left["frames"], right["frames"], strict=True):
        name = old["name"]
        require(name == new["name"] and name not in stages, "unmatched stage")
        a, b = old["state"], new["state"]
        x, y = a["joints"]["points"], b["joints"]["points"]
        require(len(x) == len(y) == 32, "point inventory")
        stages[name] = {
            "displacement_m": peak(a["displacement_m"], b["displacement_m"]),
            "different_status": sum(
                p["status"] != q["status"] for p, q in zip(x, y, strict=True)
            ),
            **{
                field: peak([p[field] for p in x], [q[field] for q in y])
                for field in (
                    "plastic_slip_m",
                    "accumulated_plastic_slip_m",
                    "traction_kpa",
                    "plastic_dissipation_kpa_m",
                )
            },
        }
    return stages


def study(work):
    jobs = {k: verify(work, k) for k in ("prod", "off", "on")}
    require(
        jobs["prod"]["stable_sha256"] == jobs["off"]["stable_sha256"],
        "disabled behavior changed",
    )
    require(
        jobs["prod"]["input_sha256"] == jobs["off"]["input_sha256"],
        "legacy input changed",
    )
    require(
        jobs["on"]["by_stage"]["recontact"] != jobs["off"]["by_stage"]["recontact"],
        "no change in recontact",
    )
    frames = differences(
        *(read(work / ("demo-" + key) / "stage-results.json") for key in ("off", "on"))
    )
    require(
        all(
            not any(frames[k].values())
            for k in ("initial_equilibrated", "shear", "open")
        ),
        "difference before recontact",
    )
    return {
        "patch_sha256": sha(PATCH),
        "test_sha256": sha(TEST),
        "jobs": jobs,
        "stage_differences": frames,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    save(args.work / "comparison.json", study(args.work))
