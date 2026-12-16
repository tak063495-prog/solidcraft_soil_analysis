"""Static admissibility of the pinned Griffiths slope. Units are m and kPa.

A kinematic witness excludes *any* equilibrated Mohr-Coulomb stress field
under the pinned supports. A static witness proves equilibrium only.
Neither certificate assumes an associated constitutive update.
"""

import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GEOMETRY = ROOT / "tests/data/griffiths_corner_geometry.json"
TAN = math.tan(math.radians(20))
K = 10 / TAN


def grid(n):
    if type(n) is not int or not 1 <= n <= 32:
        raise ValueError("invalid grid")
    g = json.loads(GEOMETRY.read_bytes())
    x = np.array(g["points_xz_m"])
    xyz = np.rint(x * 10).astype(int)
    np.testing.assert_allclose(xyz / 10, x, atol=1e-12, rtol=0)
    assert np.array_equal(
        g["fixed_x_z"],
        np.column_stack([(xyz[:, 0] == 0) | (xyz[:, 1] == 0), xyz[:, 1] == 0]),
    )
    lookup = {}
    triangles = []
    for q in g["quads"]:
        a, b, c, d = xyz[q]

        def point(i, j, a=a, b=b, c=c, d=d):
            key = tuple(
                (
                    (n - i) * (n - j) * a
                    + i * (n - j) * b
                    + i * j * c
                    + (n - i) * j * d
                ).tolist()
            )
            return lookup.setdefault(key, len(lookup))

        for i in range(n):
            for j in range(n):
                v = [point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1)]
                triangles.extend([[v[0], v[1], v[2]], [v[0], v[2], v[3]]])
    coords = np.array(list(lookup), dtype=np.int64)
    tri = np.array(triangles, dtype=int)
    scale = 10 * n * n
    a, b, c = coords[tri].transpose(1, 0, 2)
    det = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (
        b[:, 1] - a[:, 1]
    )
    if det.min() <= 0 or det.sum() != 440 * scale**2:
        raise ValueError("unexpected area")
    return coords, tri, scale


def solve(A, b, c, neq):
    import clarabel as cl

    n = len(c)
    cones = [cl.ZeroConeT(neq)] if neq else []
    cones.extend(cl.SecondOrderConeT(3) for _ in range((len(b) - neq) // 3))
    settings = cl.DefaultSettings()
    settings.max_threads = 1
    settings.verbose = False
    settings.max_iter = 140
    if not neq:
        settings.static_regularization_constant = 1e-10
        settings.tol_gap_abs = 1e-7
        settings.tol_gap_rel = 1e-7
    res = cl.DefaultSolver(
        sparse.csc_matrix((n, n)), c, A.tocsc(), b, cones, settings
    ).solve()
    if res.status not in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved):
        raise ValueError(str(res.status))
    return np.array(res.x), float(res.obj_val)


def velocity(n, F):
    X, T, M = grid(n)
    points = X / M
    x, z = points.T
    p = points[T]
    normals = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)
    normals = np.stack([normals[:, :, 1], -normals[:, :, 0]], axis=2)
    det = (p[:, :, 0] * normals[:, :, 0]).sum(axis=1)
    assert np.all(det > 0)
    ix = 2 * T[:, :, None] + np.arange(2)
    rows = np.broadcast_to(np.arange(len(T))[:, None, None], ix.shape)

    def matrix(v):
        return sparse.coo_matrix(
            (v.ravel(), (rows.ravel(), ix.ravel())), shape=(len(T), 2 * len(X))
        ).tocsr()

    div = matrix(normals)
    shear = matrix(normals[:, :, ::-1])
    deviator = matrix(normals * [1, -1])
    keep = np.column_stack([(x != 0) & (z != 0), z != 0]).ravel()
    weight = np.bincount(T.ravel(), np.repeat(det * 20 / 6, 3), minlength=len(X))
    body = sparse.csr_matrix(
        np.column_stack([np.zeros_like(x), -weight]).reshape(1, -1)
    )

    def run(factor):
        s = TAN / math.hypot(factor, TAN)
        stacked = sparse.vstack([-div, -s * deviator, -s * shear], format="csr")
        interleave = np.arange(3 * len(T)).reshape(3, -1).T.ravel()
        # Normalize strain rows per unit area and ask for a small interior
        # margin. Keep the verification independent of solver tolerances.
        A = sparse.vstack(
            [body, sparse.diags(1 / np.repeat(det, 3)) @ stacked[interleave]],
            format="csr",
        )[:, keep]
        b = np.zeros(A.shape[0])
        b[0] = 1e4
        b[1::3] = -1e-5
        c = (K / 2) * np.asarray(div.sum(axis=0)).ravel()[keep]
        v, obj = solve(A, b, c, 1)
        val = np.zeros(2 * len(X))
        val[keep] = v
        return val.reshape(-1, 2) / b[0], obj / b[0]

    return run(F)
