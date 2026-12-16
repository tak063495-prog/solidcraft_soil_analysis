"""Enclose the maximum displacement difference, including element interiors."""

import heapq
import math
import sys
from pathlib import Path

import numpy as np
from cell_grid import cell_audit, ref

read, sha = cell_audit.read, cell_audit.sha

PAIRS = [(0, 0), (1, 1), (2, 2), (3, 3), *ref.EDGES]
HALF = np.eye(4, dtype=int)
P = np.array([HALF[i] + HALF[j] for i, j in PAIRS])
# Four corners and the central octahedron split on the 01-23 diagonal.
SUB = np.array(
    [
        [0, 4, 6, 7],
        [4, 1, 5, 8],
        [6, 5, 2, 9],
        [7, 8, 9, 3],
        [4, 9, 6, 7],
        [4, 9, 7, 8],
        [4, 9, 8, 5],
        [4, 9, 5, 6],
    ]
)


def restriction(child):
    return [
        [
            int(
                P[child[i], a] * P[child[j], b]
                + (a != b) * P[child[i], b] * P[child[j], a]
            )
            for a, b in PAIRS
        ]
        for i, j in PAIRS
    ]


RESTRICT = np.array([restriction(t) for t in SUB], object)
TICKS = 10**9  # nanometres


def max_norm(v, scale, points, *, uncertainty=2):
    """All decisions use exact integer controls. Positions label lower samples."""
    best = -1
    where = None
    queue = []
    count = 0

    def add(b, d, x):
        nonlocal best, where, count
        count += 1
        norms = (b * b).sum(axis=1)
        index = int(np.argmax(norms[:4]))
        measured = math.isqrt(norms[index] * TICKS**2) // d
        if measured > best:
            best = measured
            where = x[index].tolist()
        cap = (math.isqrt(max(norms) * TICKS**2) // d) + 1
        if cap > best:
            heapq.heappush(queue, (-cap, count, b, d, x))

    for u, x in zip(v, points, strict=True):
        controls = np.asarray(
            [
                2 * u[i] if i == j else 4 * u[m] - u[i] - u[j]
                for m, (i, j) in enumerate(PAIRS)
            ],
            object,
        )
        add(controls, 2 * scale, x[:4])
    while queue and -queue[0][0] > best + uncertainty:
        _, _, b, d, x = heapq.heappop(queue)
        pieces = RESTRICT @ b
        verts = (P @ x) / 2
        for t, q in zip(SUB, pieces, strict=True):
            add(q, d * 4, verts[t])
        if count > 200000:
            raise ArithmeticError("subdivision budget")
    return {
        "min_nm": best,
        "max_nm": max(best + 1, -queue[0][0] if queue else 0),
        "sample_m": where,
        "cells_checked": count,
    }


def integers(u, v):
    parts = [float(z).as_integer_ratio() for values in (u, v) for z in values.flat]
    scale = max(d for _, d in parts)
    exact = np.array([n * (scale // d) for n, d in parts], object)
    return exact[: u.size].reshape(u.shape), exact[u.size :].reshape(v.shape), scale


def compare(coarse, fine, u, v):
    # Every accepted point has exactly certified rational barycentrics.
    x, y = (np.array(m["nodes"]) for m in (coarse, fine))
    for z in (x, y):
        np.testing.assert_array_equal(z * 256, np.rint(z * 256))
    X, Y = (np.rint(z * 256).astype(np.int64) for z in (x, y))
    U, V, D = integers(u, v)
    old, new = ref.cells(coarse), ref.cells(fine)
    for coords, cells in ((X, old), (Y, new)):
        np.testing.assert_array_equal(P @ coords[cells[:, :4]], 2 * coords[cells])
        corners = coords[cells[:, :4]]
        if not np.all(np.linalg.det(corners[:, 1:] - corners[:, :1]) > 0):
            raise ValueError("nonpositive orientation")
    on = np.zeros(len(new), bool)
    delta = np.empty((len(new), 10, u.shape[1]), object)
    for parent, b in zip(old, coarse["region_ids"], strict=True):
        candidates = np.flatnonzero((np.array(fine["region_ids"]) == b) & ~on)
        if not len(candidates):
            continue
        xyz = X[parent]
        verts = Y[new[candidates, :4]]
        possible = ((verts >= xyz.min(axis=0)) & (verts <= xyz.max(axis=0))).all(
            axis=(1, 2)
        )
        candidates = candidates[possible]
        if not len(candidates):
            continue
        coords = Y[new[candidates]]
        r = (coords - xyz[0]) @ np.linalg.inv(xyz[1:4] - xyz[0])
        active = (r.min(axis=(1, 2)) >= -1e-12) & (
            r.sum(axis=2).max(axis=1) <= 1 + 1e-12
        )
        ids = candidates[active]
        assert len(ids) == 8
        a = np.rint(4 * r[active]).astype(np.int64)
        a = np.concatenate([4 - a.sum(axis=2, keepdims=True), a], axis=2)
        assert a.min() >= 0
        np.testing.assert_array_equal(a @ xyz[:4], 4 * coords[active])
        shape = np.stack(
            [
                a[:, :, i] * (2 * a[:, :, i] - 4)
                if i == j
                else 4 * a[:, :, i] * a[:, :, j]
                for i, j in PAIRS
            ],
            axis=2,
        )
        delta[ids] = 16 * V[new[ids]] - shape.astype(object) @ U[parent]
        on[ids] = True
    assert on.all()
    out = []
    for i in range(4):
        live = np.array(fine["region_ids"]) == 1 if i == 3 else on
        out.append(max_norm(delta[live, :, i * 3 : i * 3 + 3], 16 * D, y[new[live]]))
    return out


def field(job):
    m = read(job / "inputs/mesh.json")
    data = read(job / "result.json")
    assert data["complete"]
    return m, np.hstack(
        [np.array(f["state"]["displacement_m"]) for f in data["frames"]]
    )


def run(first, second):
    if not __debug__:
        raise RuntimeError("enable assertions")
    m, u = field(first)
    n, v = field(second)
    return {
        "checksums": [sha(f / "result.json") for f in (first, second)],
        "peaks": compare(m, n, u, v),
    }


if __name__ == "__main__":
    import json

    root, old = map(Path, sys.argv[1:])
    import grid_compare

    for key in ["previous", *grid_compare.CASES]:
        a, b = (
            (old / "graded3", old / "child3")
            if key == "previous"
            else (root / (key + "-1"), root / (key + "-2"))
        )
        data = run(a, b)
        (root / (key + "-peak.json")).write_text(
            json.dumps(data, indent=2) + "\n", encoding="utf8", newline="\n"
        )
        print(key, [r["max_nm"] for r in data["peaks"]], flush=True)
