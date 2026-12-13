"""Positive 8th-degree moment matching on the existing shifted P8 seam points."""

import math

import numpy as np
from normal_load import MASS, ROOT
from normal_opening import ALPHA, FACES
from spatial import quadrature


def shape_at(lam):
    """Lagrange basis of the quartic face in the saved local node order."""
    lam = np.asarray(lam)
    if (
        lam.ndim != 2
        or lam.shape[1] != 3
        or not np.isfinite(lam).all()
        or np.any(lam < -1e-13)
        or np.any(abs(lam.sum(axis=1) - 1) > 1e-13)
    ):
        raise ValueError("invalid barycentric points")
    factors = [np.ones_like(lam)]
    for j in range(4):
        factors.append(factors[-1] * (4 * lam - j) / (j + 1))
    a = np.array(factors)
    return np.stack([a[i, :, 0] * a[j, :, 1] * a[k, :, 2] for i, j, k in ALPHA], axis=1)


def match(lam, weights):
    """Smallest weighted L2 correction per face. Require a positive rule."""
    w = np.asarray(weights, dtype=float)
    if (
        len(w) < 45
        or w.shape != (len(lam),)
        or not np.all(np.isfinite(w))
        or np.min(w) <= 0
        or abs(w.sum() - 0.5) > 1e-13
    ):
        raise ValueError("expected positive weights on a half square")
    shape = shape_at(lam)
    basis = np.array(
        [
            math.comb(8, i)
            * math.comb(8 - i, j)
            * lam[:, 0] ** i
            * lam[:, 1] ** j
            * lam[:, 2] ** (8 - i - j)
            for i in range(9)
            for j in range(9 - i)
        ]
    )
    # Each Bernstein basis function has the same integral 1/(2*45).
    rhs = 1 / 90 - basis @ w
    adjust, _, rank, _ = np.linalg.lstsq(basis * np.sqrt(w), rhs, rcond=None)
    proposed = w + np.sqrt(w) * adjust
    if rank != 45 or not np.all(proposed > 0):
        raise ValueError("rank deficient or nonpositive rule")
    np.testing.assert_allclose(basis @ proposed, 1 / 90, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        shape.T @ (proposed[:, None] * shape), 0.5 * ROOT.T @ MASS, rtol=0, atol=2e-14
    )
    return proposed


def active_rule(xy, parent, area, indices):
    if (
        xy.shape != (2660, 2)
        or parent.shape != (len(xy),)
        or area.shape != parent.shape
        or not np.isin(parent, [0, 1]).all()
    ):
        raise ValueError("expected two P8 faces")
    shapes = np.zeros((len(xy), 25))
    corrected = np.zeros_like(area)
    for f in (0, 1):
        keep = parent == f
        x, y = xy[keep].T
        lam = np.column_stack((1 - np.maximum(x, y), abs(x - y), np.minimum(x, y)))
        np.testing.assert_allclose(lam @ FACES[f], xy[keep], rtol=0, atol=5e-15)
        shapes[np.ix_(keep, indices[f])] = shape_at(lam)
        corrected[keep] = match(lam, area[keep])
    return shapes, corrected


def grid_rule(depth, indices):
    """Duffy 6x6 per child, four congruent children at each subdivision."""
    if type(depth) is not int or not 0 <= depth <= 6:
        raise ValueError("unsupported depth")
    triangles = np.eye(3)[None]
    for _ in range(depth):
        a, b, c = triangles.transpose(1, 0, 2)
        d, e, f = (a + b) / 2, (b + c) / 2, (c + a) / 2
        triangles = np.concatenate(
            [np.stack(v, axis=1) for v in ((a, d, f), (d, b, e), (f, e, c), (d, e, f))]
        )
    w, points, _ = quadrature(6)
    shape = shape_at((points @ triangles).reshape(-1, 3))
    half = np.tile(w * (0.5 / len(triangles)), len(triangles))
    np.testing.assert_allclose(
        shape.T @ (half[:, None] * shape), 0.5 * ROOT.T @ MASS, rtol=0, atol=2e-14
    )
    out = np.zeros((2, len(shape), 25))
    for i, row in enumerate(indices):
        out[i][:, row] = shape
    return out.reshape(-1, 25), np.tile(half, 2)
