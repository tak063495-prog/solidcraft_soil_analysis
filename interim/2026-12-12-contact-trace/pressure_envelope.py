"""Locate the center of compression using the lower field and local excess mass."""

import numpy as np
from normal_opening import ALPHA, DEPTH, ROUND_M, affine_positive, pieces, planes


def affine_moments(values):
    """Mean of each barycentric coordinate times the positive part of a plane."""
    order = np.argsort(values, axis=1)
    a, b, c = np.take_along_axis(values, order, axis=1).T
    result = np.zeros(values.shape, dtype=float)
    whole = a >= 0
    result[whole] = (values[whole].sum(axis=1, keepdims=True) + values[whole]) / 12
    rows = np.flatnonzero((a < 0) & (b <= 0) & (c > 0))
    # One triangle, with peak C and edge fractions measured from C.
    x = c[rows] / (c[rows] - a[rows])
    y = c[rows] / (c[rows] - b[rows])
    result[rows[:, None], order[rows]] = (c[rows] * x * y / 12)[
        :, None
    ] * np.column_stack((x, y, 4 - x - y))
    rows = np.flatnonzero((a < 0) & (b > 0))
    # B' and C' are the zero crossings from B and C toward A. Integrate
    # B C B' and C C' B' without subtracting an almost full triangle.
    u, v = b[rows], c[rows]
    x = u / (u - a[rows])
    y = v / (v - a[rows])
    s = u + v
    result[rows[:, None], order[rows]] = (
        x[:, None] * np.column_stack((s * x, s * (2 - x) + u, s + v))
        + ((1 - x) * y * v)[:, None] * np.column_stack((x + y, 1 - x, 3 - y))
    ) / 12
    return result


def envelope(coefficients, depth=DEPTH):
    """Bound the centroid of max(0, coefficients) on the unit square.

    The result is None if the lower bound on total force vanishes.
    As in normal_opening, ROUND_M is a numerical pad, not directed rounding.
    """
    return integrate_bounds(coefficients, depth, affine_bounds)[1]


def affine_bounds(block):
    lower, upper = planes(block)
    _, mass = affine_positive(lower)
    _, cap = affine_positive(upper)
    weights = affine_moments(lower)
    delta = cap - mass
    if np.min(delta) < -ROUND_M:
        raise ValueError("inverted affine envelope")
    return mass, weights, delta


def integrate_bounds(coefficients, depth, mixed):
    """Combine local lower mass, barycentric moments and nonnegative slack."""
    force = 0.0
    moment = np.zeros(2)
    excess, left, right = [], [], []
    for area, block, corners, positive in pieces(coefficients, depth, True):
        if positive:
            base = block - ROUND_M
            mass = base.mean(axis=1)
            weights = base @ ((ALPHA + 1) / 105)
            delta = np.full(len(block), 2 * ROUND_M)
        else:
            mass, weights, delta = mixed(block)
        force += area * mass.sum()
        moment += area * np.einsum("ij,ijk->k", weights, corners)
        excess.append(area * np.maximum(0, delta))
        left.append(corners.min(axis=1))
        right.append(corners.max(axis=1))
    budget = np.concatenate(excess) if excess else np.empty(0)
    bounds = np.array([force, force + budget.sum()])
    if force <= 0:
        return bounds, None
    origin = moment / force
    # At the lower field's centroid its centered moment is zero. Only
    # additional nonnegative mass can move it, within each leaf's extent.
    lower = budget @ np.minimum(0, np.vstack(left) - origin)
    upper = budget @ np.maximum(0, np.vstack(right) - origin)
    box = origin[:, None] + np.column_stack((lower, upper)) / force
    box += np.array([-1.0, 1.0]) * 1e-12
    return bounds, np.clip(box, 0.0, 1.0)
