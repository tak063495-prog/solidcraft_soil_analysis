"""Overlay the two nonnested resolutions on a common ideal rational grid."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import peak
from cell_grid import build, ref
from peak import sha
from scipy.spatial import cKDTree

SCALE = 96


def coordinates(mesh):
    x = np.array(mesh["nodes"])
    y = np.rint(SCALE * x).astype(np.int64)
    np.testing.assert_allclose(x, y / SCALE, atol=3e-16, rtol=0)
    cells = ref.cells(mesh)
    np.testing.assert_array_equal(peak.P @ y[cells[:, :4]], 2 * y[cells])
    return y


def pullback(mesh, values, grid, ratio):
    x, y = coordinates(mesh), coordinates(grid)
    target = ref.cells(grid)
    centers = y[target[:, :4]].sum(axis=1)
    tree = cKDTree(centers)
    owner = np.zeros(len(target), bool)
    result = np.empty((len(y), values.shape[1]), object)
    seen = np.zeros(len(y), bool)
    den = 2 * ratio
    for tet in ref.cells(mesh):
        p = x[tet[:4]]
        top = p.max(axis=0)
        low = p.min(axis=0)
        ids = np.asarray(
            tree.query_ball_point(2 * (top + low), int(2 * max(top - low)), p=np.inf)
        )
        # Search by approximate barycentrics, then certify membership,
        # rational interpolation weights and complete coverage exactly.
        r = (centers[ids] - 4 * p[0]) @ np.linalg.inv(p[1:] - p[0])
        ids = ids[(r.min(axis=1) > 0) & (r.sum(axis=1) < 4)]
        assert len(ids) == ratio**3 and not owner[ids].any()
        owner[ids] = True
        nodes = np.unique(target[ids])
        a = np.rint(den * (y[nodes] - p[0]) @ np.linalg.inv(p[1:] - p[0])).astype(int)
        a = np.column_stack([den - a.sum(axis=1), a])
        assert a.min() >= 0
        np.testing.assert_array_equal(a @ p, den * y[nodes])
        shape = np.stack(
            [
                a[:, i] * (2 * a[:, i] - den) if i == j else 4 * a[:, i] * a[:, j]
                for i, j in peak.PAIRS
            ],
            axis=1,
        )
        v = shape.astype(object) @ values[tet]
        old = seen[nodes]
        np.testing.assert_array_equal(v[old], result[nodes[old]])
        result[nodes] = v
        seen[nodes] = True
    assert owner.all() and seen.all()
    return result, den**2


def mass():
    # Mean product of Bernstein basis functions by the simplex monomial formula.
    def product(a, b):
        return 6 * math.prod(math.factorial(int(i)) for i in a + b) / math.factorial(7)

    weight = np.array([1 if i == j else 2 for i, j in peak.PAIRS])
    bern = np.array([[product(a, b) for b in peak.P] for a in peak.P]) * np.outer(
        weight, weight
    )
    M = np.eye(10)
    M[4:, 4:] *= 2
    M[4:, :4] = -peak.P[4:] / 2
    return M.T @ bern @ M


def compare(first, second):
    m, u = peak.field(first)
    n, v = peak.field(second)
    grid = build("inward", 6, 0.125, comparison=True)[0]
    U, V, D = peak.integers(u, v)
    a, p = pullback(m, U, grid, 3)
    b, q = pullback(n, V, grid, 2)
    delta = q * a - p * b
    scale = D * p * q
    xyz = coordinates(grid) / SCALE
    cells = ref.cells(grid)
    verts = xyz[cells[:, :4]]
    volumes = np.linalg.det(verts[:, 1:] - verts[:, :1]) / 6
    assert np.all(volumes > 0)
    rows = []
    gram = mass()
    for j in range(4):
        live = (
            np.array(grid["region_ids"]) == 1 if j == 3 else np.ones(len(cells), bool)
        )
        vol = volumes[live]
        assert abs(vol.sum() - (0.5 if j == 3 else 1)) < 1e-13
        t = cells[live]
        ix = slice(3 * j, 3 * j + 3)
        gap = delta[:, ix][t]
        row = peak.max_norm(gap, scale, xyz[t])

        def norm(w, vol=vol):
            return math.sqrt(np.einsum("e,ejk,ij,eik->", vol, w, gram, w))

        err = norm(gap.astype(float) / scale)
        row["relative_l2"] = err / norm(b[:, ix].astype(float)[t] / (q * D))
        row["rms_mm"] = 1000 * err / math.sqrt(vol.sum())
        print(j, row, flush=True)
        rows.append(row)
    return {
        "ideal_grid_ticks_per_metre": SCALE,
        "overlay_elements": len(cells),
        "artifacts": [sha(z / "result.json") for z in (first, second)],
        "stages": rows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path(sys.argv[1])
    d = compare(root / "inward-2-2", root / "inward-2-3")
    (root / "overlay.json").write_text(
        json.dumps(d, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )
