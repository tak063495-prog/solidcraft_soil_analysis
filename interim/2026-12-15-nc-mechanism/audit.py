"""Reconstruct prescribed releases, check rejection history and diagnose the local peak."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from arc import internal, physical, prepare, read
from nc_excavation_cases import inputs

JOBS = {
    "orig-split": "original",
    "half": "original",
    "base": "bottom",
    "base-split": "bottom",
    "side": "supported",
    "repeat-side": "supported",
    "side9": "side9",
    "small-split": "coarse",
    "coarse": "coarse",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solution(job):
    status = read(job / "status.json")
    key = "result" if status["state"] == "succeeded" else "incomplete"
    file = job / (key + ".json")
    assert digest(file) == status["artifact_sha256"]
    run = read(file)
    assert run["complete"] == (key == "result") and status["state"] in {
        "succeeded",
        "failed",
    }
    return run


def model(job):
    mesh = read(job / "inputs/mesh.json")
    data = solution(job)
    state = data["last_committed"]
    active = np.array(state["active_elements"])
    geom, offset = prepare(mesh, data["integration_points"])
    assert np.all(np.diff(offset) == 27)
    nodes = np.unique(np.array(mesh["tetrahedra10"])[active])
    free = np.zeros((len(mesh["nodes"]), 3), bool)
    free[nodes] = True
    for constraint in data["case"]["boundary"]["constraints"]:
        direction = constraint["direction"]
        assert sum(abs(x) for x in direction) == 1 and constraint["value_m"] == 0
        group = mesh["node_sets"][constraint["node_set"]]
        idx = direction.index(1)
        assert np.all(np.array(state["displacement_m"])[group, idx] == 0)
        free[group, idx] = False
    base = physical(mesh, data["ground"], active, 0, True)[0]
    hold = np.array(data["excavation_audits"][0]["initial_holding_load_kn"]).reshape(
        -1, 3
    )
    return mesh, data, state, active, geom, offset, free, base, hold


def audit(job):
    mesh, data, state, active, geom, offset, free, base, hold = model(job)
    name = job.name
    generation = inputs(
        JOBS[name],
        half=name in ["half", "repeat-side"],
        split=name not in ["base", "coarse"],
    )
    for f, value in zip(["mesh", "ground", "case"], generation, strict=True):
        assert read(job / f"inputs/{f}.json") == value
    manifest = read(job / "job.json")
    status = read(job / "status.json")
    assert (
        manifest["job_id"] == status["job_id"]
        and data["provenance"] == manifest["binding"]["identity"]
    )
    for key, stamp in manifest["binding"]["files_sha256"].items():
        assert digest(job / key) == stamp
    accepted = [0] * 4
    rejected = [0] * 4
    progress = [0.0] * 4
    splits = []
    linear = force = 0.0
    log = job / "progress.jsonl"
    events = [json.loads(line) for line in log.read_bytes().splitlines()]
    assert len(events) == status["progress_events"]
    for index, e in enumerate(events, 1):
        assert index == e["sequence"] and e["job_id"] == status["job_id"]
        ev = e["progress"]
        k = ev["stage_index"]
        assert not k or progress[k - 1] == 1
        if ev["kind"] == "linear_solved":
            r = ev["linear_solve"]
            v = r["true_relative_residual"]
            assert 0 <= v <= 1e-10
            linear = max(linear, v)
            if r["method"] == "split_lu":
                splits.append(v)
        if ev["kind"] == "accepted":
            assert (
                progress[k] < ev["progress"] <= 1
                and 0 <= ev["relative_force_residual"] <= 1e-8
            )
            progress[k] = ev["progress"]
            force = max(force, ev["relative_force_residual"])
            accepted[k] += 1
        if ev["kind"] == "rejected":
            rejected[k] += 1
        assert accepted[k] + rejected[k] <= 2000
    path = [a for a in data["attempts"] if a["stage"] == "excavate_upper"]
    last = 0.0
    for a in path:
        assert a["progress_from"] == last
        if a["accepted"]:
            last = a["progress_to"]
        else:
            assert a["committed_state_unchanged_on_rejection"]
    assert accepted[-1] + rejected[-1] == len(path)
    assert progress == [1.0, 1.0, 1.0, last] and last == state["stage_progress"]
    assert data["complete"] == (last == 1)
    assert state["stage_index"] == 3 and state["boundary_factor"] == 0
    old = data["frames"][2]["state"]
    assert state["joints"] == old["joints"]
    for e in np.flatnonzero(~active):
        sl = slice(offset[e], offset[e + 1])
        assert state["material_states"][sl] == old["material_states"][sl]
    assert sum(active) == len(active) // 2
    assert len(data["frames"]) == 3 + int(data["complete"])
    f, y = internal(
        mesh,
        data["ground"],
        state["material_states"],
        active,
        geom,
        offset,
        state["element_material_ids"],
    )
    released = (1 - last) * hold
    np.testing.assert_allclose(
        released.ravel(), state["excavation_release_load_kn"], atol=2e-12, rtol=0
    )
    target = base + released
    np.testing.assert_allclose(
        target.ravel(), state["applied_nodal_load_kn"], atol=3e-12, rtol=0
    )
    rel = np.linalg.norm((target - f)[free]) / max(np.linalg.norm(target), 1.0)
    assert rel <= 1e-8 and y <= 1e-8
    if last == 1:
        assert np.count_nonzero(state["excavation_release_load_kn"]) == 0
        assert data["frames"][-1]["state"] == state
    return {
        "case": JOBS[name],
        "support": len(mesh["node_sets"]["bottom"]),
        "complete": data["complete"],
        "step": data["case"]["stages"][2]["initial_increment"],
        "accepted": accepted,
        "rejected": rejected,
        "progress": last,
        "last_target": path[-1]["progress_to"],
        "max_force": force,
        "max_linear": linear,
        "split_solves": len(splits),
        "max_split": max(splits, default=None),
        "reassembled": float(rel),
        "release_norm_kn": float(np.linalg.norm(released)),
        "yield_max": float(y),
        "free": int(free.sum()),
        "reason": data["failure_reason"],
        "sha256": status["artifact_sha256"],
        "log": digest(log),
        "binding": data["provenance"],
    }


def compare(root):
    state = [solution(root / k)["last_committed"] for k in ["side", "repeat-side"]]
    mesh = read(root / "side/inputs/mesh.json")
    nodes = np.unique(np.array(mesh["tetrahedra10"])[state[0]["active_elements"]])
    u, v = [np.array(s["displacement_m"])[nodes] for s in state]
    assert len(nodes) == 125 and all(s["stage_progress"] == 1 for s in state)
    return {
        "max_difference_m": float(np.linalg.norm(u - v, axis=1).max()),
        "relative": float(np.linalg.norm(u - v) / np.linalg.norm(v)),
    }


def support_function(strain, pc, m):
    """Maximize stress : strain on the current MCC ellipse, engineering shear."""
    vol = strain[:, :3].sum(axis=1)
    j = ((strain[:, :3] - vol[:, None] / 3) ** 2).sum(axis=1) + 0.5 * (
        strain[:, 3:] ** 2
    ).sum(axis=1)
    return 0.5 * pc * (vol + np.sqrt(vol**2 + 2 * m * m * j / 3))


def mechanism(root):
    job = root / "orig-split"
    _mesh, data, state, active, geom, _offset, free, base, hold = model(job)
    observed = read(root / "observed/observed.json")
    assert (
        state == observed["last_committed"]
        and data["failure_reason"] == observed["failure_reason"]
    )
    rec = read(root / "observed/retry.json")
    n = int(free.sum())
    b = np.array(rec["rhs"])
    assert b.shape == (n,)
    a = np.array(rec["matrix_column_major"]).reshape(n, n).T
    _, s, v = np.linalg.svd(a)
    x = np.linalg.solve(a, b)
    vec = np.array([sum(c * v[-1, i] for i, c in row) for row in rec["rows"]]).reshape(
        -1, 3
    )
    assert np.all(vec[~free] == 0)
    vec /= np.sum(-vec * hold)
    live = np.flatnonzero(active)
    pts = [state["material_states"][27 * e + i] for e in live for i in range(27)]
    strain = np.vstack([-geom[i]["b"] @ vec[geom[i]["nodes"]].ravel() for i in live])
    pc = np.array([p["preconsolidation_pressure_kpa"] for p in pts])
    stress = np.array([p["effective_stress_compression_positive_kpa"] for p in pts])
    w = np.hstack([geom[i]["weight"] for i in live])
    m = data["ground"]["materials"][0]["mcc"]["critical_state_m"]
    capacity = w @ support_function(strain, pc, m)
    current = w @ (stress * strain).sum(axis=1)
    final = np.sum(base * vec)
    assert abs(current - (final + state["stage_progress"] - 1)) < 1e-7
    return {
        "progress": rec["event"]["progress"],
        "failure": rec["reason"],
        "retry_sha256": digest(root / "observed/retry.json"),
        "largest": s[0],
        "smallest": s[-1],
        "next": s[-2],
        "condition": s[0] / s[-1],
        "alignment": abs(x @ v[-1]) / np.linalg.norm(x),
        "vertical_norm_fraction": np.linalg.norm(vec[:, 2]) / np.linalg.norm(vec),
        "current": current,
        "full": final,
        "capacity": capacity,
        "frozen_pc_upper": 1 + capacity - final,
        "required_weighted_factor": final / capacity,
    }


def turning(folder):
    rows = [
        json.loads(line) for line in (folder / "points.jsonl").read_bytes().splitlines()
    ]
    for i, row in enumerate(rows):
        assert (
            row["index"] == i
            and 0 <= row["force"] <= 1e-8
            and 0 <= row["linear"] <= 1e-10
            and row["arc"] <= 1e-12
            and row["max_strain"] <= 0.02
        )
    peak = max(rows, key=lambda r: r["progress"])
    pos = peak["index"]
    result = {
        "points": len(rows),
        "ds": rows[0]["step"],
        "peak_index": pos,
        "peak": peak["progress"],
        "last": rows[-1]["progress"],
        "max_force": max(r["force"] for r in rows),
        "max_linear": max(r["linear"] for r in rows),
        "min_sigma": min(r["sigma_min"] for r in rows),
        "end_reassembled": read(folder / "final.json")["reassembled"],
        "history": digest(folder / "points.jsonl"),
    }
    if "det_sign" in peak:
        assert 0 < pos < len(rows) - 1
        assert all(r["slope"] > 0 for r in rows[: pos + 1]) and all(
            r["slope"] < 0 for r in rows[pos + 1 :]
        )
        assert rows[pos - 1]["det_sign"] == 1 and rows[pos + 1]["det_sign"] == -1
        turn = read(folder / f"turn-{pos + 1}.json")
        assert turn["progress"] == peak["progress"] and turn["reassembled"] <= 1e-8
        result.update(peak_reassembled=turn["reassembled"], det_change=True)
    return result


if __name__ == "__main__":
    root = Path(sys.argv[1])
    vals = {k: audit(root / k) for k in JOBS}
    arcs = {
        k: turning(root / k)
        for k in (
            "peak10",
            "peak20",
            "support10",
            "base20",
            "long9",
            "long25",
            "half20",
        )
    }
    assert (
        vals["orig-split"]["progress"]
        < arcs["peak10"]["peak"]
        < vals["orig-split"]["last_target"]
    )
    result = {
        "jobs": vals,
        "mechanism": mechanism(root),
        "supported_comparison": compare(root),
        "arcs": arcs,
    }
    Path(sys.argv[2]).write_text(
        json.dumps(result, allow_nan=False, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
