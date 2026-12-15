"""Read the lower side only. Cross-check the Tri6 surface integral by quadrature."""

import json
import sys
from pathlib import Path

import numpy as np
from cell_audit import close, read, ref, sha


def surface(mesh, r, case):
    coords = np.asarray(mesh["nodes"])
    index = np.array(mesh["node_sets"]["Seam:a"])
    assert np.all(coords[index, 2] == 0.5)
    local = {i: j for j, i in enumerate(index)}
    xyz = coords[index, :2]
    topology = ref.topology(mesh)
    triangles = []
    area = 0.0
    integral = np.zeros(4)
    u = -1000 * np.column_stack(
        [np.array(f["state"]["displacement_m"])[index, 2] for f in r["frames"]]
    )
    for key in mesh["face_sets"]["Seam:a"]:
        (owner,) = topology[tuple(sorted(key))]
        assert mesh["region_ids"][owner] == 1
        q = ref.face(mesh, owner, key)
        ids = [local[node] for node in q["nodes"]]
        assert np.all(q["area_vector"][:, 2] > 0)
        a = q["area_vector"][:, 2]
        area += float(a.sum())
        integral += a @ (q["shape"] @ u[ids])
        triangles.append(ids)
    close(area, 1.0)
    assert {i for face in triangles for i in face} == set(range(len(index)))
    close(integral, [f["mean_settlement_mm"] for f in case["frames"]], 1e-12)
    mobilized = []
    for frame in r["frames"][:3]:
        points = frame["state"]["joints"]["points"]
        t = np.array([p["traction_kpa"] for p in points])
        assert np.all(t[:, 2] < 0) and all(p["status"] == "stick" for p in points)
        assert all(p["accumulated_plastic_slip_m"] == 0 for p in points)
        mobilized.append(
            float(np.max(np.linalg.norm(t[:, :2], axis=1) / (-0.3 * t[:, 2])))
        )
    return {
        "xy": xyz.tolist(),
        "faces": triangles,
        "settlement_mm": u.tolist(),
        "max_friction_fraction": mobilized,
    }


def interpolate(data, query):
    xy = np.asarray(data["xy"])
    values = np.asarray(data["settlement_mm"])
    result = np.full((len(query), 4), np.nan)
    for nodes in data["faces"]:
        a, b, c = xy[nodes[:3]]
        rs = (query - a) @ np.linalg.inv(np.stack([b - a, c - a]))
        l = np.column_stack([1 - rs.sum(axis=1), rs])
        valid = np.min(l, axis=1) >= -1e-12
        l = l[valid]
        z = (
            np.column_stack([l * (2 * l - 1), 4 * l * np.roll(l, -1, axis=1)])
            @ values[nodes]
        )
        old = result[valid]
        overlap = np.isfinite(old[:, 0])
        close(old[overlap], z[overlap], 1e-11)
        result[valid] = z
    assert np.isfinite(result).all()
    return result


def compare(first, second):
    xy = np.asarray(second["xy"])
    u = np.asarray(second["settlement_mm"])
    coarse = interpolate(first, xy)
    close(interpolate(second, xy), u, 1e-12)
    # Exact quadratic mass matrix via a tensor-product rule of degree 7.
    x, w = np.polynomial.legendre.leggauss(4)
    x = (x + 1) / 2
    w = w / 2
    l = np.array([[1 - s - (1 - s) * t, s, (1 - s) * t] for s in x for t in x])
    weights = np.array(
        [wi * wj * (1 - s) for s, wi in zip(x, w, strict=True) for wj in w]
    )
    N = np.column_stack([l * (2 * l - 1), 4 * l * np.roll(l, -1, axis=1)])
    integrals = np.zeros((2, 4))
    area = 0.0
    for nodes in second["faces"]:
        a, b, c = xy[nodes[:3]]
        d = abs(np.linalg.det([b - a, c - a]))
        area += d / 2
        exact = interpolate(first, N @ xy[nodes])
        close(exact, N @ coarse[nodes], 1e-11)
        z = N @ u[nodes]
        integrals[0] += d * (weights @ (z * z))
        integrals[1] += d * (weights @ ((z - exact) ** 2))
    close(area, 1.0)
    return {
        "relative_l2": np.sqrt(integrals[1] / integrals[0]).tolist(),
        "rms_mm": np.sqrt(integrals[1]).tolist(),
        "max_node_gap_mm": np.max(np.abs(u - coarse), axis=0).tolist(),
    }


def build(root, record, output):
    if not __debug__:
        raise RuntimeError("run without -O")
    source = read(record)
    traces = {}
    for key, c in source["cases"].items():
        job = root / key
        assert sha(job / "result.json") == c["artifact"]
        traces[key] = surface(
            read(job / "inputs/mesh.json"), read(job / "result.json"), c
        )
        print(key, traces[key]["max_friction_fraction"], flush=True)
    pairs = {}
    for a, b in [
        ("fast12", "fast96"),
        ("fast96", "fine"),
        ("graded2", "child2"),
        ("graded3", "child3"),
    ]:
        pairs[a + "-" + b] = compare(traces[a], traces[b])
    data = {"record_sha256": sha(record), "fields": traces, "differences": pairs}
    output.write_text(
        json.dumps(data, allow_nan=False, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    build(*map(Path, sys.argv[1:]))
