"""Integrate the quartic inside the definitely compressed part of each mixed leaf."""

from math import factorial

import numpy as np
from normal_opening import ALPHA, DEPTH, ROUND_M, affine_positive, planes
from pressure_envelope import integrate_bounds


def gauss_triangle():
    """Positive tensor rule on (u,(1-u)v,(1-u)(1-v)), normalized to unit mass."""
    a, wa = np.polynomial.legendre.leggauss(4)
    b, wb = np.polynomial.legendre.leggauss(3)
    u = np.repeat((a + 1) / 2, 3)
    v = np.tile((b + 1) / 2, 4)
    return np.column_stack((u, (1 - u) * v, (1 - u) * (1 - v))), np.kron(wa, wb) * (
        1 - u
    ) / 2


NODES, WEIGHTS = gauss_triangle()
MULTIPLIER = np.array(
    [24 / (factorial(i) * factorial(j) * factorial(k)) for i, j, k in ALPHA]
)


def triangle_moments(block, vertices, fraction):
    """Integrate all three original barycentric coordinates times a quartic."""
    # Degree five including the moment, hence degrees at most six and five
    # after inserting the coordinate map and its Jacobian.
    lam = NODES @ vertices
    powers = np.stack([np.ones_like(lam), lam, lam**2, lam**3, lam**4])
    values = np.zeros(lam.shape[:2])
    for (i, j, k), c in zip(ALPHA, (block * MULTIPLIER).T, strict=True):
        values += (
            c[:, None] * powers[i, :, :, 0] * powers[j, :, :, 1] * powers[k, :, :, 2]
        )
    return fraction[:, None] * np.einsum("nq,nqi,q->ni", values, lam, WEIGHTS)


def partial_triangles(lower):
    """Yield row indices, barycentric vertices and fractions on cut triangles."""
    order = np.argsort(lower, axis=1)
    lo, mid, hi = np.take_along_axis(lower, order, axis=1).T
    for one, flags in (
        (True, (lo < 0) & (mid <= 0) & (hi > 0)),
        (False, (lo < 0) & (mid > 0)),
    ):
        rows = np.flatnonzero(flags)
        if not len(rows):
            continue
        a, b, c = np.eye(3)[order[rows]].transpose(1, 0, 2)
        h = hi[rows]
        if one:
            x = h / (h - lo[rows])
            y = h / (h - mid[rows])
            p = c + x[:, None] * (a - c)
            q = c + y[:, None] * (b - c)
            yield rows, np.stack((c, p, q), axis=1), x * y
        else:
            m = mid[rows]
            x = m / (m - lo[rows])
            y = h / (h - lo[rows])
            p = b + x[:, None] * (a - b)
            q = c + y[:, None] * (a - c)
            yield rows, np.stack((b, c, p), axis=1), x
            yield rows, np.stack((c, q, p), axis=1), (1 - x) * y


def clipped_moments(block, lower):
    """Integrate a quartic on {lower > 0}, without subtracting thin polygons."""
    moments = np.zeros_like(lower, dtype=float)
    full = (lower.min(axis=1) >= 0) & (lower.max(axis=1) > 0)
    moments[full] = block[full] @ ((ALPHA + 1) / 105)
    for rows, triangles, fractions in partial_triangles(lower):
        moments[rows] += triangle_moments(block[rows], triangles, fractions)
    return moments


def quartic_bounds(block):
    lower, upper = planes(block)
    inside, _ = affine_positive(lower)
    possible, _ = affine_positive(upper)
    # On {lower>0}, p-ROUND_M is a nonnegative lower field. Outside it,
    # positive mass is confined to {lower<=0<upper} and is at most the
    # distance between the parallel planes times the area of that strip.
    moments = clipped_moments(block - ROUND_M, lower)
    if np.min(moments) < -ROUND_M or np.any(possible + 1e-14 < inside):
        raise ValueError("inconsistent clipped triangle")
    moments = np.maximum(moments, 0.0)
    gap = (upper - lower).max(axis=1)
    delta = 2 * ROUND_M * inside + gap * (np.maximum(possible - inside, 0.0) + 1e-14)
    return moments.sum(axis=1), moments, delta


def clipped_bounds(coefficients, depth=DEPTH):
    return integrate_bounds(coefficients, depth, quartic_bounds)
