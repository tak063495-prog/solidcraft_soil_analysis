"""Bound the central displacement defect with signs retained up to each control."""

import numpy as np
from chain_bounds import ATTO, ROOT, K, up
from patch_moments import (
    DEN,
    DEPTH,
    WEIGHT_DEPTH,
    coefficients,
    grouped_cells,
    occupied,
)


def jumps(free, layout, signed):
    guess, unit, error = signed
    if (
        guess.shape != (600,)
        or guess.dtype != object
        or any(type(v) is not int for v in guess)
        or type(error) is not int
        or error < 0
        or type(unit) is not int
        or unit <= 0
        or free.shape != (750,)
        or free.dtype != bool
        or free.sum() != 600
    ):
        raise ValueError("invalid signed displacement defect")
    left, right = layout[:2]
    if any(
        a.shape != (25,) or a.dtype.kind not in "iu" or a.min() < 0 or a.max() >= 250
        for a in (left, right)
    ):
        raise ValueError("invalid pair indices")
    full = np.zeros(750, object)
    full[free] = guess
    field = full.reshape(250, 3)
    # Keep the actual rational solve, with a uniform verified remainder in am.
    diff = (field[left] - field[right]) * ATTO
    active = free.reshape(250, 3).astype(int)
    pad = (active[left] + active[right]).astype(object) * (unit * error)
    return diff, pad, unit


def controls(h, diff, pad):
    if (
        h.shape != (15, 15)
        or diff.shape != (15, 3)
        or pad.shape != diff.shape
        or min(pad.flat) < 0
        or any(x.dtype != object for x in (h, diff, pad))
    ):
        raise ValueError("invalid signed controls")
    a, b, c = (abs(h @ diff) + abs(h) @ pad).T
    square = a * a + b * b
    length = ROOT(square)
    return length + (length * length < square).astype(object) + up(3 * c, 2)


def projected(support, free, layout, signed, depth=DEPTH):
    """A signed center with entrywise solver error, integrated on occupied cells."""
    if not np.array_equal(support.ix, layout[2]):
        raise ValueError("different signed center layout")
    diff, pad, scale = jumps(free, layout, signed)
    delta, groups = grouped_cells(support, depth)
    total = np.zeros(25, object)
    for (face, patch), mask in sorted(groups.items()):
        ids = support.ix[face]
        h, unit = coefficients(depth, patch)
        upper = controls(h, diff[ids], pad[ids])
        total[ids] += abs(h).T @ occupied(delta, mask) @ upper
    den = 2 * 4**WEIGHT_DEPTH * 16 ** (2 * delta) * DEN * unit**2 * scale
    return up(K * total, den)
