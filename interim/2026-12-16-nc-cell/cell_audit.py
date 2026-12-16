"""Independent nodal balance for the pressure-controlled, dry NC-01 benchmark."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(HERE.parent / "2026-12-16-nc-branch"))
import fem_reference as ref
from nc_cell import cell
from orientation import certify
from verify_high_order import internal, prepare

# mesh level, integration order, initial excavation divisor, sparse solve
CASES = {
    "t12": (0, 3, 128, False),
    "t96": (1, 3, 128, False),
    "revised": (1, 3, 128, False, 1, 0.1875),
    "half": (1, 3, 256, False),
    "order4": (1, 4, 128, False),
    "order5": (1, 5, 128, False),
    "medium": (1, 3, 64, False),
    "dense8": (1, 3, 8, False),
    "fast12": (0, 3, 8, True),
    "fast96": (1, 3, 8, True),
    "fine": (2, 3, 8, True),
    **{f"path{k}": (1, 3, 8, False, k) for k in (2, 4, 8)},
    **{
        f"{key}{k}": (level, 3, 8, True, 1, k / 16)
        for level, key in [(1, "graded"), (2, "child")]
        for k in (2, 3)
    },
}


def settings(level, order, divisions, sparse, refine_path=1, base_height=0.25):
    return {
        "level": level,
        "order": order,
        "divisions": divisions,
        "sparse": sparse,
        "refine_path": refine_path,
        "base_height": base_height,
    }


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def close(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def loads(mesh, active, factor, exposed=100.0):
    # Only for the axis-aligned NC cube with affine quadratic elements.
    # Closed-form integral of Tet10 shape functions: -V/20 per corner, V/5
    # per edge node. On Tri6, each corner has zero integral, each edge A/3.
    xyz = np.asarray(mesh["nodes"])
    cells = ref.cells(mesh)
    result = np.zeros_like(xyz, dtype=float)
    cut = np.zeros_like(result)
    for t in cells[active]:
        x = xyz[t]
        vol = np.linalg.det(x[1:4] - x[0]) / 6
        assert vol > 0
        for k, (i, j) in enumerate(ref.EDGES):
            np.testing.assert_array_equal(x[k + 4], (x[i] + x[j]) / 2)
        result[t[:4], 2] += vol
        result[t[4:], 2] -= 4 * vol
    area = np.zeros(5)
    for face, owners in ref.topology(mesh).items():
        live = [i for i in owners if active[i]]
        if len(live) != 1:
            continue
        points = xyz[list(face)]
        a, b, c = points
        size = np.linalg.norm(np.cross(b - a, c - a)) / 2
        nodes = ref.face_nodes(mesh, live[0], face)[3:]
        assert len(nodes) == 3
        # Compute normal from the known cube geometry, independently of
        # solver face flags, winding and the chamber face set.
        for axis in (0, 1):
            side = a[axis]
            if side in (0.0, 1.0) and np.all(points[:, axis] == side):
                area[axis] += size
                result[nodes, axis] += (1 - 2 * side) * 100 * size / 3
                break
        else:
            z = a[2]
            assert np.all(points[:, 2] == z)
            if z == 1:
                area[2] += size
                result[nodes] += np.array([1.0, 0.5, -100.0 - 5.0 * factor]) * size / 3
            elif z == 0:
                area[3] += size
            elif z == 0.5:
                if not np.all(active):
                    area[4] += size
                    cut[nodes, 2] -= exposed * size / 3
            else:
                raise ValueError("unexpected exterior face")
    close(area, [2, 2, 1, 1, 0] if np.all(active) else [1, 1, 0, 1, 1])
    return result + cut, cut


def contact(data, state, mesh):
    xyz = np.array(mesh["nodes"])
    u = np.array(state["displacement_m"])
    out = np.zeros_like(u)
    stress = []
    area = 0.0
    for p, q in zip(
        data["joint_integration_points"], state["joints"]["points"], strict=True
    ):
        a, b = p["nodes_a"], p["nodes_b"]
        shape = np.array(p["shape"])
        w = p["weight_m2"]
        assert w > 0
        area += w
        close(shape @ xyz[a], p["position_m"])
        close(shape @ xyz[b], p["position_m"])
        close(p["normal"], [0, 0, 1])
        close(shape @ (u[b] - u[a]), q["jump_m"])
        traction = np.array(q["traction_kpa"])
        stress.append(traction)
        force = shape[:, None] * w * traction
        out[a] -= force
        out[b] += force
    close(area, 1)
    stress = np.array(stress)
    close(
        stress[:, 2],
        1e6
        * np.minimum(0, np.array([q["jump_m"][2] for q in state["joints"]["points"]])),
        1e-8,
    )
    assert np.all(np.linalg.norm(stress[:, :2], axis=1) <= 0.3 * (-stress[:, 2]) + 1e-8)
    return out


def audit(job, params, exe, *, expected=None):
    args = settings(*params)
    order = args["order"]
    report = json.loads(subprocess.check_output([exe, "diagnose-stages-job", job]))
    assert report["state"] == "succeeded" and not report["constraint_set_gaps"]
    assert report["artifact_sha256"] == sha(job / "result.json")
    r = read(job / "result.json")
    model = tuple(
        read(job / "inputs" / (f + ".json")) for f in ("mesh", "ground", "case")
    )
    assert model == (cell(**args) if expected is None else expected)
    mesh, _, _ = model
    assert r["complete"] and r["last_committed"] == r["frames"][-1]["state"]
    assert r["provenance"]["solver_binary_sha256"] == sha(exe)
    assert report["excavation_release_norm_kn"] == 0 and len(report["stages"]) == 4
    xyz = np.array(mesh["nodes"])
    geometry, index = prepare(mesh, r["integration_points"])
    assert np.all(np.diff(index) == order**3)
    bottom = mesh["node_sets"]["bottom"]
    cells = ref.cells(mesh)
    lower = np.array(mesh["region_ids"]) == 1
    lower_nodes = np.unique(cells[lower])
    # Integrate the displacement over the lower block's original top
    # surface, also during contact. Each quadratic triangle has area/3
    # on the midpoints and no resultant on the corners.
    _, virtual = loads(mesh, lower, 0.0, exposed=1.0)
    weights = -virtual[:, 2]
    close(weights.sum(), 1.0)
    assert set(np.flatnonzero(weights)) <= set(mesh["node_sets"]["Seam:a"])
    upper = np.unique(cells[~lower])
    assert not set(upper) & set(lower_nodes)
    a = r["excavation_audits"]
    assert len(a) == 1 and a[0]["removed_element_count"] == sum(lower)
    close(a[0]["removed_volume_m3"], 0.5)
    assert a[0]["zero_release_relative_force_residual"] <= 1e-8
    hold = np.array(a[0]["initial_holding_load_kn"]).reshape(-1, 3)
    close(hold.sum(axis=0), [1.0, 0.5, -10.0], 1e-6)
    close(hold[upper], 0.0)
    frames = []
    for k, (frame, total) in enumerate(
        zip(
            r["frames"],
            [[1, 0.5, -120], [1, 0.5, -125], [1, 0.5, -120], [0, 0, -110]],
            strict=True,
        )
    ):
        state = frame["state"]
        active = np.array(state["active_elements"])
        np.testing.assert_array_equal(
            active, lower if k == 3 else np.ones(len(cells), bool)
        )
        assert state["stage_progress"] == float(k != 0) and state[
            "boundary_factor"
        ] == int(k == 1)
        assert report["stages"][k]["accepted_progress"] == 1.0
        assert frame["joint_support"]["unrestrained_modes"] == 0
        u = np.array(state["displacement_m"])
        close(u[bottom], 0, 1e-14)
        f, cut = loads(mesh, active, int(k == 1))
        close(f.ravel(), state["applied_nodal_load_kn"])
        close(f.sum(axis=0), total)
        close(frame["applied_force_kn"], total)
        close(frame["support_reaction_kn"], np.negative(total), 1e-6)
        bulk, y = internal(
            mesh,
            r["ground"],
            state["material_states"],
            active,
            geometry,
            index,
            state["element_material_ids"],
        )
        if k < 3:
            joint = contact(r, state, mesh)
            close(joint[upper].sum(axis=0), [1, 0.5, -110.0 - 5.0 * int(k == 1)], 1e-6)
            if k == 2:
                expected_hold = -joint
                expected_hold[upper] = 0
            bulk += joint
        else:
            prior = r["frames"][2]["state"]
            assert state["joints"] == prior["joints"]
            assert np.count_nonzero(state["excavation_release_load_kn"]) == 0
            close(expected_hold - cut, hold, 2e-7)
            for i in np.flatnonzero(~active):
                sl = slice(index[i], index[i + 1])
                assert state["material_states"][sl] == prior["material_states"][sl]
            close(u[upper], np.array(prior["displacement_m"])[upper])
        residual = bulk - f
        reaction = residual[bottom].sum(axis=0)
        close(reaction, frame["support_reaction_kn"], 1e-7)
        moment = np.cross(xyz, f).sum(axis=0) + np.cross(
            xyz[bottom], residual[bottom]
        ).sum(axis=0)
        close(moment, 0.0, 1e-6)
        residual[bottom] = 0
        ratio = float(np.linalg.norm(residual) / max(1, np.linalg.norm(f)))
        assert (
            ratio <= 1e-10 and frame["relative_force_residual"] <= 1e-10 and y <= 1e-8
        )
        orientation = certify(mesh, active, u, allow_curved=expected is not None)
        assert orientation["orientation"] == "positive"
        frames.append(
            {
                "name": frame["name"],
                "force": ratio,
                "reaction_kn": reaction.tolist(),
                "moment_kn_m": moment.tolist(),
                "yield": float(y),
                "min_j_bound": orientation["lower"],
                "mean_settlement_mm": float(-1000.0 * (weights @ u[:, 2])),
                "max_u_mm": float(
                    np.max(np.linalg.norm(u[np.unique(cells[active])], axis=1)) * 1000
                ),
            }
        )
    attempts = r["geostatic"]["attempts"] + r["attempts"]
    assert all(
        t["accepted"] or t["committed_state_unchanged_on_rejection"] for t in attempts
    )
    assert all(t["relative_force_residual"] <= 1e-10 for t in attempts if t["accepted"])
    linear = max(
        json.loads(line)["progress"]["linear_solve"]["true_relative_residual"]
        for line in (job / "progress.jsonl").read_bytes().splitlines()
        if b'"linear_solved"' in line
    )
    assert linear <= 1e-10
    return {
        "elements": len(cells),
        **args,
        "provenance": r["provenance"],
        "artifact": report["artifact_sha256"],
        "stages": report["stages"],
        "frames": frames,
        "linear": linear,
        "hold": hold.sum(axis=0).tolist(),
        "zero_release": a[0]["zero_release_relative_force_residual"],
    }


def prolong(fine, coarse, v):
    from refine_surface_support import refine_with_supports

    generated, details = refine_with_supports(coarse, ["bottom"])
    for name in ("nodes", "region_ids", "tetrahedra10"):
        assert generated[name] == fine[name]
    xyz = np.asarray(fine["nodes"])
    cxyz = np.asarray(coarse["nodes"])
    values = np.full((len(xyz), v.shape[1]), np.nan)
    for nodes, parent in zip(
        ref.cells(fine), details["parent_of_element"], strict=True
    ):
        ids = coarse["tetrahedra10"][parent]
        corners = cxyz[ids]
        natural = np.linalg.solve(
            (corners[1:4] - corners[0]).T, (xyz[nodes] - corners[0]).T
        ).T
        assert natural.min() >= -1e-14 and natural.sum(axis=1).max() <= 1 + 1e-14
        N = ref.basis(natural)[0]
        close(N @ corners, xyz[nodes], 1e-14)
        predicted = N @ v[ids]
        seen = np.isfinite(values[nodes, 0])
        close(values[nodes][seen], predicted[seen], 1e-14)
        values[nodes] = predicted
    assert np.isfinite(values).all()
    return values


def paired(first, second, *, transfer=prolong):
    """Use the second solution as reference. Exclude inactive material."""

    def solution(job):
        r = read(job / "result.json")
        m = read(job / "inputs/mesh.json")
        states = [f["state"] for f in r["frames"]]
        return (
            m,
            np.hstack([np.asarray(s["displacement_m"]) for s in states]),
            states,
            r["integration_points"],
        )

    coarse, v, old, rule = solution(first)
    mesh, u, new, gauss = solution(second)
    same = all(coarse[k] == mesh[k] for k in ("nodes", "region_ids", "tetrahedra10"))
    if not same:
        v = transfer(mesh, coarse, v)
    cells = ref.cells(mesh)
    # On affine Tet10s products of quadratic displacements have degree four.
    totals = np.zeros((4, 3))
    for e in range(len(cells)):
        q = ref.volume(mesh, e, independent=True, independent_order=4)
        ids = q["nodes"]
        w = q["weight"]
        integrals = np.column_stack(
            [np.full(4, w.sum())]
            + [
                (w @ ((q["shape"] @ field[ids]) ** 2)).reshape(4, 3).sum(axis=1)
                for field in (u, u - v)
            ]
        )
        if mesh["region_ids"][e] != 1:
            integrals[-1] = 0
        totals += integrals
    close(totals[:, 0], [1.0, 1.0, 1.0, 0.5])
    matches = same and rule == gauss
    rows = []
    for i, (a, b) in enumerate(zip(old, new, strict=True)):
        volume, squared, diff = totals[i]
        active = np.asarray(b["active_elements"])
        ids = np.unique(cells[active])
        delta = (u - v)[ids, 3 * i : 3 * i + 3]
        gap = np.linalg.norm(delta, axis=1)
        row = {
            "relative_l2": float(np.sqrt(diff / squared)),
            "rms_gap_mm": float(np.sqrt(diff / volume) * 1000),
            "max_gap_mm": float(gap.max() * 1000),
            "node": int(ids[gap.argmax()]),
        }
        if matches:
            selected = [j for j, p in enumerate(gauss) if active[p["element_index"]]]
            for key, label in [
                ("effective_stress_compression_positive_kpa", "stress_kpa"),
                ("preconsolidation_pressure_kpa", "pc_kpa"),
                ("plastic_strain_compression_positive", "ep"),
            ]:
                x, y = (
                    np.asarray([s["material_states"][j][key] for j in selected])
                    for s in (a, b)
                )
                row["max_abs_" + label] = float(np.max(np.abs(x - y)))
        rows.append(row)
    return rows


def control(job, twin, exe):
    data = json.loads(subprocess.check_output([exe, "diagnose-stages-job", job]))
    assert data["state"] == "failed" and not data["constraint_set_gaps"]
    s = data["stages"][-1]
    assert s["rejection_state_preserved"] and s["accepted_progress"] < 1
    orig = read(twin / "result.json")
    raw = read(job / "incomplete.json")
    assert sha(job / "incomplete.json") == data["artifact_sha256"]
    assert not raw["complete"] and raw["frames"] == orig["frames"][:3]
    assert raw["provenance"]["solver_binary_sha256"] == sha(exe)
    for name in ("mesh", "ground", "case"):
        k = "inputs/" + name + ".json"
        expected = read(twin / k)
        if name == "case":
            assert (
                expected["joint_system"]["joints"][0].pop("exposed_pressure_kpa") == 100
            )
        assert expected == read(job / k)
    close(raw["last_committed"]["stage_progress"], s["accepted_progress"])
    force = np.asarray(raw["excavation_audits"][0]["initial_holding_load_kn"]).reshape(
        -1, 3
    )
    close(force.sum(axis=0), [1, 0.5, -110], 1e-6)
    return {
        "twin": twin.name,
        "artifact": data["artifact_sha256"],
        "stage": s,
        "hold": force.sum(axis=0).tolist(),
    }


def record(root, output):
    if not __debug__:
        raise RuntimeError("run without -O")
    exe = root / "soil-fem-3d.exe"
    results = {}
    for key, params in CASES.items():
        print("audit", key, flush=True)
        results[key] = audit(root / key, params, exe)
    pairs = {}
    for a, b in (
        ("fast12", "fast96"),
        ("fast96", "fine"),
        ("dense8", "fast96"),
        ("dense8", "t96"),
        ("medium", "t96"),
        ("t96", "half"),
        ("t96", "order4"),
        ("order4", "order5"),
        ("t12", "t96"),
        ("dense8", "path2"),
        ("path2", "path4"),
        ("path4", "path8"),
        ("graded2", "child2"),
        ("graded3", "child3"),
        ("graded3", "revised"),
    ):
        rows = paired(root / a, root / b)
        pairs[a + "-" + b] = rows
        print(a, b, rows[-1], flush=True)
    controls = {
        k: control(root / k, root / twin, exe)
        for k, twin in [("air", "dense8"), ("air12", "t12")]
    }
    data = {"cases": results, "differences": pairs, "open": controls}
    output.write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    record(*map(Path, sys.argv[1:]))
