"""Audit actual jobs and diagnostic paths, without turning arc points into accepted stages."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from branch_trace import Geometry, inputs, read
from fem_reference import basis, volume
from orientation import certify
from refine_surface_support import refine_with_supports
from verify_high_order import internal, physical, prepare

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def diagnose(exe, job):
    data = subprocess.check_output([exe, "diagnose-stages-job", job])
    report = json.loads(data)
    assert report["schema"] == "soil-fem-stages-diagnosis/1"
    return report


def job_data(job, exe, key):
    report = diagnose(exe, job)
    coarse = key.startswith("coarse")
    expected = key.startswith("support") or coarse
    assert report["state"] == ("succeeded" if expected else "failed")
    file = job / ("result.json" if expected else "incomplete.json")
    assert sha(file) == report["artifact_sha256"]
    data = read(file)
    mesh = read(job / "inputs/mesh.json")
    kind = (
        "supported" if expected else ("bottom" if key == "base-split" else "original")
    )
    order = {"q4": 4, "q5": 5, "support4": 4, "support5": 5}.get(key, 3)
    if coarse:
        kind, order = "supported-coarse", int(key[-1])
    generated, ground, case = inputs(kind, order=order)
    assert (
        generated == mesh
        and ground == read(job / "inputs/ground.json")
        and case == read(job / "inputs/case.json")
    )
    sizes = [len(g["missing_midside_nodes"]) for g in report["constraint_set_gaps"]]
    if coarse:
        # Opposite planes share a node-set name. Three corners of each
        # interface triangle lie on those planes, but its midsides need not.
        assert sizes == [3, 3]
        for g in report["constraint_set_gaps"]:
            assert g["affected_exterior_faces"] == 2
            axis = {"lower_x": 0, "lower_y": 1}[g["node_set"]]
            assert all(
                mesh["nodes"][i][axis] == 0.5 and mesh["nodes"][i][2] == 0.5
                for i in g["missing_midside_nodes"]
            )
    else:
        assert sizes == ([16] if kind == "original" else [])
    state = data["last_committed"]
    active = np.array(state["active_elements"])
    assert (sum(active), len(active)) == ((6, 12) if coarse else (48, 96))
    geom, indices = prepare(mesh, data["integration_points"])
    assert np.all(np.diff(indices) == order**3)
    old = data["frames"][2]["state"]
    assert state["joints"] == old["joints"]
    assert state["stage_index"] == 3 and state["boundary_factor"] == 0
    for i in np.flatnonzero(~active):
        sl = slice(indices[i], indices[i + 1])
        assert state["material_states"][sl] == old["material_states"][sl]
    free = np.zeros_like(mesh["nodes"], dtype=bool)
    free[np.unique(np.array(mesh["tetrahedra10"])[active])] = True
    for entry in case["boundary"]["constraints"]:
        nodes = mesh["node_sets"][entry["node_set"]]
        idx = entry["direction"].index(1.0)
        free[nodes, idx] = False
        assert np.all(np.array(state["displacement_m"])[nodes, idx] == 0.0)
    base = physical(mesh, data["ground"], active, 0.0, True)[0]
    hold = np.array(data["excavation_audits"][0]["initial_holding_load_kn"]).reshape(
        -1, 3
    )
    lam = state["stage_progress"]
    release = (1 - lam) * hold
    target = base + release
    np.testing.assert_allclose(
        target.ravel(), state["applied_nodal_load_kn"], rtol=0, atol=3e-12
    )
    np.testing.assert_allclose(
        release.ravel(), state["excavation_release_load_kn"], rtol=0, atol=3e-12
    )
    f, y = internal(
        mesh,
        data["ground"],
        state["material_states"],
        active,
        geom,
        indices,
        state["element_material_ids"],
    )
    relative = float(
        np.linalg.norm((target - f)[free]) / max(1, np.linalg.norm(target))
    )
    assert (
        relative <= 1.0e-8
        and y <= 1.0e-8
        and (np.count_nonzero(release) == 0) == expected
    )
    last = report["stages"][-1]
    assert last["accepted_progress"] == lam
    assert [j["accepted_progress"] for j in report["stages"][:3]] == [1.0] * 3
    assert all(
        a["accepted"] or a["committed_state_unchanged_on_rejection"]
        for a in data["attempts"]
    )
    assert all(
        a["relative_force_residual"] <= 1e-8 for a in data["attempts"] if a["accepted"]
    )
    events = [
        json.loads(line) for line in (job / "progress.jsonl").read_bytes().splitlines()
    ]
    assert len(events) == read(job / "status.json")["progress_events"]
    for i, v in enumerate(events, 1):
        assert v["sequence"] == i and v["job_id"] == report["job_id"]
    linear = max(
        v["progress"]["linear_solve"]["true_relative_residual"]
        for v in events
        if v["progress"]["kind"] == "linear_solved"
    )
    assert linear <= 1.0e-10
    certificate = certify(mesh, active, state["displacement_m"])
    assert certificate["orientation"] == "positive"
    return {
        "order": order,
        "accepted": lam,
        "attempted": last["last_rejected_target"],
        "linear": linear,
        "force": relative,
        "release": float(np.linalg.norm(release)),
        "geometry": certificate,
        "artifact": report["artifact_sha256"],
        "input": data["provenance"],
        "history": sha(job / "progress.jsonl"),
    }


def check_path(folder, job):
    meta = read(folder / "input.json")
    assert (
        meta["source"]
        == read(job / "status.json")["artifact_sha256"]
        == sha(job / "incomplete.json")
    )
    assert meta["job_id"] == read(job / "job.json")["job_id"]
    assert read(folder / "status.json")["reason"] == "inversion"
    mesh = read(job / "inputs/mesh.json")
    active = read(job / "incomplete.json")["last_committed"]["active_elements"]
    probe = Geometry(mesh, np.array(active))
    rows = [
        json.loads(line) for line in (folder / "path.jsonl").read_bytes().splitlines()
    ]
    assert all(
        0 <= r["force"] <= 1e-11
        and 0 <= r["linear"] <= 1e-10
        and r["arc"] <= 1e-12
        and r["max_strain"] <= 0.02
        for r in rows
    )
    prev = meta["origin"]
    distance = 0.0
    for i, row in enumerate(rows, 1):
        assert row["number"] == i and row["distance"] > distance
        assert row["step"] == meta["ds"] * 2.0 ** (-row["cuts"])
        assert (
            abs(row["progress"] - prev - (row["distance"] - distance) * row["slope"])
            < 1e-14
        )
        distance = row["distance"]
        prev = row["progress"]
    assert rows[-1]["min_j"] < 0 and min(r["lower"] for r in rows[:-1]) > 0
    assert max(r["slope"] for r in rows[1:]) < 0
    result = {
        "job": meta["job_id"],
        "points": len(rows),
        "step": meta["ds"],
        "history": sha(folder / "path.jsonl"),
        "max_force": max(r["force"] for r in rows),
        "max_linear": max(r["linear"] for r in rows),
    }
    for name, i, kind in [
        ("before", -2, "positive"),
        ("final", -1, "negative_at_vertex"),
    ]:
        snapshot = read(folder / (name + ".json"))
        assert (
            snapshot["progress"] == rows[i]["progress"]
            and snapshot["distance"] == rows[i]["distance"]
        )
        assert snapshot["reassembled"] <= 1e-8
        u = snapshot["displacement_m"]
        assert probe.evaluate(np.array(u))["lower"] == rows[i]["lower"]
        c = certify(mesh, active, u)
        assert c["orientation"] == kind and abs(c["lower"] - rows[i]["lower"]) < 1e-12
        result[name] = {
            "position": snapshot["distance"],
            "progress": snapshot["progress"],
            "force": snapshot["reassembled"],
            "geometry": c,
            "sha256": sha(folder / (name + ".json")),
        }
    return result


def compare(job, source):
    def run(path):
        file = path / read(path / "status.json")["artifact"]
        assert sha(file) == read(path / "status.json")["artifact_sha256"]
        return read(file)

    a, b = run(job), run(source)
    assert a["last_committed"] == b["last_committed"]
    assert a["excavation_audits"] == b["excavation_audits"]
    assert a["failure_reason"] == b["failure_reason"]
    assert [
        (s["stage"], s["progress_from"], s["progress_to"], s["accepted"])
        for s in a["attempts"]
    ] == [
        (s["stage"], s["progress_from"], s["progress_to"], s["accepted"])
        for s in b["attempts"]
    ]


def displacements(root):
    mesh = read(root / "supported/inputs/mesh.json")
    active = np.array(mesh["region_ids"]) == 1
    nodes = np.unique(np.array(mesh["tetrahedra10"])[active])
    assert len(nodes) == 125
    fields = []
    for key in ("supported", "support4", "support5"):
        state = read(root / key / "result.json")["last_committed"]
        np.testing.assert_array_equal(state["active_elements"], active)
        fields.append(np.array(state["displacement_m"])[nodes])
    return {
        f"{i + 3}-{j + 3}": float(np.linalg.norm(fields[i] - fields[j], axis=1).max())
        for i, j in ((0, 1), (1, 2), (0, 2))
    }


def prolongation(fine, coarse, field):
    """Evaluate the coarse displacement polynomial at each active fine node."""
    generated, audit = refine_with_supports(coarse, ["bottom"])
    for k in ("tetrahedra10", "region_ids", "nodes"):
        assert generated[k] == fine[k]
    result = np.full_like(np.array(fine["nodes"], dtype=float), np.nan)
    for i, parent in enumerate(audit["parent_of_element"]):
        if fine["region_ids"][i] != 1:
            continue
        nodes = np.array(fine["tetrahedra10"][i])
        xyz = np.array(fine["nodes"])[nodes]
        ids = np.array(coarse["tetrahedra10"][parent])
        corners = np.array(coarse["nodes"])[ids]
        local = np.linalg.solve((corners[1:4] - corners[0]).T, (xyz - corners[0]).T).T
        assert local.min() >= 0 and local.sum(axis=1).max() <= 1
        N = basis(local)[0]
        np.testing.assert_array_equal(N @ corners, xyz)
        values = N @ field[ids]
        seen = np.isfinite(result[nodes, 0])
        np.testing.assert_allclose(
            values[seen], result[nodes[seen]], atol=1e-14, rtol=0
        )
        result[nodes] = values
    assert np.isfinite(result[:, 0]).sum() == 125
    return result


def spatial(root, n):
    def load(key):
        folder = root / key
        mesh = read(folder / "inputs/mesh.json")
        u = read(folder / "result.json")["last_committed"]["displacement_m"]
        return mesh, np.array(u)

    fine, u = load("supported" if n == 3 else f"support{n}")
    coarse, v = load(f"coarse{n}")
    parent = prolongation(fine, coarse, v)
    ids = np.flatnonzero(np.isfinite(parent[:, 0]))
    gap = np.linalg.norm(u[ids] - parent[ids], axis=1)
    index = int(ids[gap.argmax()])

    def integrate(order):
        total = np.zeros(3)
        for i in np.flatnonzero(np.array(fine["region_ids"]) == 1):
            q = volume(fine, i, independent=True, independent_order=order)
            actual = q["shape"] @ u[q["nodes"]]
            diff = actual - q["shape"] @ parent[q["nodes"]]
            total += q["weight"] @ np.column_stack(
                [np.ones(len(actual)), (actual**2).sum(axis=1), (diff**2).sum(axis=1)]
            )
        assert abs(total[0] - 0.5) < 1e-12
        return total

    totals = integrate(5)
    np.testing.assert_allclose(totals, integrate(4), atol=1e-25, rtol=1e-11)
    return {
        "max_node_gap_m": float(gap.max()),
        "node": index,
        "position": fine["nodes"][index],
        "relative_l2": float(np.sqrt(totals[2] / totals[1])),
        "rms_gap_m": float(np.sqrt(totals[2] / totals[0])),
    }


def record(root, old, output):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    exe = root / "soil-fem-3d.exe"
    compare(root / "replica", old / "orig-split")
    compare(root / "supported", old / "side")
    jobs = {
        k: job_data((old if k == "base-split" else root) / k, exe, k)
        for k in [
            "replica",
            "q4",
            "q5",
            "base-split",
            "supported",
            "support4",
            "support5",
            "coarse3",
            "coarse4",
            "coarse5",
        ]
    }
    paths = {
        k: check_path(root / k, old / ("base-split" if k == "base" else "orig-split"))
        for k in ["forward", "fine", "base"]
    }
    assert (
        paths["forward"]["final"]["geometry"]["node"]
        == paths["fine"]["final"]["geometry"]["node"]
    )
    result = {
        "solver": sha(exe),
        "jobs": jobs,
        "paths": paths,
        "max_displacement_gap_m": displacements(root),
    }
    result["spatial"] = {str(n): spatial(root, n) for n in (3, 4, 5)}
    output.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    record(*map(Path, sys.argv[1:]))
