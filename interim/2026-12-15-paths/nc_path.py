"""Check the original NC-01 mesh, prescribed load path and accepted increments."""

import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

INPUTS = {
    "mesh.json": "7a06d97f21bb3d0563f153c2d68e6c6a397ac6201f676fd7a93fb24a85d0db4d",
    "ground.json": "4425eb1929eee7f2deaf2afb8a1140df25ce13508005a76866da83bfc025fc80",
    "stages-refined.json": "1f1ce51249c7687726e9ee896f0a1f1bac22865fad74ede3f2061816963c11f6",
}
PATHS = ("geostatic_equilibration", "load", "unload", "excavate_upper")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def deck(inputs, limit, polish, recheck=False, checked=False):
    for name, stamp in INPUTS.items():
        assert digest(inputs / name) == stamp, name
    data = read(inputs / "stages-refined.json")
    settings = data["settings"]
    settings["mcc_midpoint_refinement"] = True
    if limit is not None:
        assert 0 < limit <= 0.05
        settings["mcc_trial_strain_limit"] = limit
    if polish or checked:
        assert not (polish and checked)
        del settings["dense_lu_refinement"]
        settings["dense_residual_method"] = (
            "checked_polish" if checked else "coordinate_polish"
        )
    if recheck:
        settings["mcc_recheck_step"] = True
    return data


def run(solver, inputs, job, limit, polish, recheck, checked):
    case = job.with_suffix(".json")
    data = deck(inputs, limit, polish, recheck, checked)
    with case.open("x") as stream:
        json.dump(data, stream, indent=2)
    subprocess.run(
        [
            solver,
            "prepare-durable-stages-job",
            inputs / "mesh.json",
            inputs / "ground.json",
            case,
            "10",
            job,
        ],
        check=True,
    )
    subprocess.run([solver, "run-stages-job", job], check=False)


def reassemble(inputs, result):
    """Use the saved stresses with a separate shape-function and force implementation."""
    import numpy as np

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    from verify_high_order import internal, physical, prepare

    mesh = read(inputs / "mesh.json")
    ground = result["ground"]
    state = result["last_committed"]
    active = np.array(state["active_elements"])
    assert len(active) == 96 and active.sum() == 48 and state["stage_index"] == 3
    assert state["boundary_factor"] == 0 and state["surface_pressure_kpa"] == 0
    unload = result["frames"][2]["state"]
    assert state["joints"] == unload["joints"]
    quads, offsets = prepare(mesh, result["integration_points"])
    assert np.all(np.diff(offsets) == 27)
    for e in np.flatnonzero(~active):
        span = slice(offsets[e], offsets[e + 1])
        assert state["material_states"][span] == unload["material_states"][span]
    force, yield_max = internal(
        mesh,
        ground,
        state["material_states"],
        active,
        quads,
        offsets,
        state["element_material_ids"],
    )
    base = physical(mesh, ground, active, 0, True)[0].ravel()
    (release,) = result["excavation_audits"]
    assert release["removed_element_count"] == 48
    hold = np.array(release["initial_holding_load_kn"])
    target = base + (1 - state["stage_progress"]) * hold
    np.testing.assert_allclose(
        target, state["applied_nodal_load_kn"], atol=3e-12, rtol=0
    )
    nodes = np.unique(np.array(mesh["tetrahedra10"])[active])
    free = np.setdiff1d(nodes, mesh["node_sets"]["bottom"])
    assert len(free) * 3 == 348
    residual = (target.reshape(-1, 3) - force)[free]
    relative = float(np.linalg.norm(residual) / max(np.linalg.norm(target), 1.0))
    assert relative <= 1e-8
    return {
        "free_dofs": 348,
        "relative_force": relative,
        "max_normalized_yield": float(yield_max),
        "min_mean_stress_kpa": min(
            sum(s["effective_stress_compression_positive_kpa"][:3]) / 3
            for i, s in enumerate(state["material_states"])
            if active[i // 27]
        ),
        "max_displacement_m": float(
            np.linalg.norm(np.array(state["displacement_m"])[nodes], axis=1).max()
        ),
    }


def audit(inputs, job):
    binding = read(job / "job.json")
    status = read(job / "status.json")
    assert binding["job_id"] == status["job_id"]
    for key, stamp in binding["binding"]["files_sha256"].items():
        assert digest(job / key) == stamp
    for name in ("mesh.json", "ground.json"):
        assert digest(job / "inputs" / name) == INPUTS[name]
    case = read(job / "inputs/case.json")
    settings = case["settings"]
    limit = settings.get("mcc_trial_strain_limit")
    polish = settings.get("dense_residual_method") == "coordinate_polish"
    recheck = settings.get("mcc_recheck_step", False)
    checked = settings.get("dense_residual_method") == "checked_polish"
    assert case == deck(inputs, limit, polish, recheck, checked)
    state = status["state"]
    artifacts = {
        "succeeded": "result.json",
        "failed": "incomplete.json",
        "checkpointed": "checkpoint.json",
    }
    assert state in artifacts and status["artifact"] == artifacts[state], state
    path = job / status["artifact"]
    assert digest(path) == status["artifact_sha256"]
    data = read(path)
    result = data.get("run", data)
    assert result["provenance"] == binding["binding"]["identity"]
    assert result["complete"] == (state == "succeeded")
    events = [json.loads(x) for x in (job / "progress.jsonl").read_bytes().splitlines()]
    assert len(events) == status["progress_events"]
    stages = [
        {
            "name": name,
            "accepted": 0,
            "rejected": 0,
            "progress": 0.0,
            "force": 0.0,
            "linear": 0.0,
            "max_partitions": 0,
        }
        for name in PATHS
    ]
    last = 0
    for i, entry in enumerate(events, 1):
        assert entry["sequence"] == i and entry["job_id"] == status["job_id"]
        e = entry["progress"]
        idx = e["stage_index"]
        assert idx == last or (idx == last + 1 and stages[last]["progress"] == 1.0)
        last = idx
        row = stages[idx]
        assert row["name"] == e["stage"]
        row["max_partitions"] = max(
            e["maximum_material_partitions"] or 0, row["max_partitions"]
        )
        if e["kind"] == "attempt_started":
            linear = 0.0
        elif e["kind"] == "linear_solved":
            val = e["linear_solve"]["true_relative_residual"]
            assert 0 <= val <= 1e-10
            linear = max(linear, val)
        elif e["kind"] == "accepted":
            assert (
                row["progress"] < e["progress"] <= 1
                and 0 <= e["relative_force_residual"] <= 1e-8
            )
            row["progress"] = e["progress"]
            row["force"] = max(e["relative_force_residual"], row["force"])
            row["linear"] = max(row["linear"], linear)
            row["accepted"] += 1
        elif e["kind"] == "rejected":
            row["rejected"] += 1
        assert row["accepted"] + row["rejected"] <= 2000
    reasons = Counter()
    tracks = {k: 0.0 for k in PATHS[1:]}
    for a in result["attempts"]:
        assert tracks[a["stage"]] == a["progress_from"]
        if a["accepted"]:
            tracks[a["stage"]] = a["progress_to"]
            assert 0 <= a["relative_force_residual"] <= 1e-8
        else:
            assert a["committed_state_unchanged_on_rejection"]
            reason = a["reason"]
            reasons[
                "strain_limit" if "trial strain increment" in reason else reason
            ] += 1
    for row in stages[1:]:
        assert row["progress"] == tracks[row["name"]]
        attempts = [a for a in result["attempts"] if a["stage"] == row["name"]]
        assert len(attempts) == row["accepted"] + row["rejected"]
        assert sum(a["accepted"] for a in attempts) == row["accepted"]
    frames = result["frames"]
    assert [f["name"] for f in frames] == ["initial_equilibrated", *PATHS[1:]][
        : len(frames)
    ]
    for f in frames:
        assert 0 <= f["relative_force_residual"] <= 1e-8
    if result["complete"]:
        assert len(frames) == 4 and not result["failure_reason"]
        assert all(row["progress"] == 1 for row in stages)
        assert sum(result["last_committed"]["active_elements"]) == 48
    return {
        "job_id": status["job_id"],
        "state": state,
        "complete": result["complete"],
        "limit": limit,
        "polish": polish,
        "method": settings.get("dense_residual_method", "dense_lu_refinement"),
        "recheck": recheck,
        "rechecked_steps": sum(
            event["progress"]["reason"] == "material_repartition_step"
            for event in events
        ),
        "binding": binding["binding"]["identity"],
        "result_sha256": status["artifact_sha256"],
        "progress_sha256": digest(job / "progress.jsonl"),
        "reason": result["failure_reason"],
        "stages": stages,
        "cutbacks": dict(reasons),
        "reassembly": reassemble(inputs, result)
        if tracks["excavate_upper"] > 0
        else None,
    }


def compare_endpoints(root, left, right):
    """Compare the displacement vectors on exactly matching accepted load levels."""
    import numpy as np

    states = []
    for name in (left, right):
        report = read(Path(__file__).with_name(name + ".json"))
        job = root / name
        document = job / "incomplete.json"
        assert digest(document) == report["result_sha256"]
        assert digest(job / "inputs/mesh.json") == INPUTS["mesh.json"]
        states.append(read(document)["last_committed"])
    a, b = states
    for key in (
        "stage_index",
        "stage_progress",
        "active_elements",
        "boundary_factor",
        "surface_pressure_kpa",
    ):
        assert a[key] == b[key]
    assert a["stage_index"] == 3
    mesh = read(root / left / "inputs/mesh.json")
    nodes = np.unique(np.array(mesh["tetrahedra10"])[np.array(a["active_elements"])])
    x, y = (np.array(s["displacement_m"])[nodes] for s in states)
    return {
        "names": [left, right],
        "progress": a["stage_progress"],
        "active_nodes": len(nodes),
        "max_displacement_difference_mm": float(
            1000 * np.linalg.norm(x - y, axis=1).max()
        ),
        "relative_to_second": float(np.linalg.norm(x - y) / np.linalg.norm(y)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("job", type=Path)
    parser.add_argument("--run", type=Path, metavar="SOLVER")
    parser.add_argument("--limit", type=float)
    methods = parser.add_mutually_exclusive_group()
    methods.add_argument("--polish", action="store_true")
    methods.add_argument("--checked", action="store_true")
    parser.add_argument("--recheck", action="store_true")
    if not __debug__:
        parser.error("enable assertions")
    args = parser.parse_args()
    if args.run:
        run(
            args.run,
            args.inputs,
            args.job,
            args.limit,
            args.polish,
            args.recheck,
            args.checked,
        )
    report = audit(args.inputs, args.job)
    print(json.dumps(report, indent=2, allow_nan=False))
