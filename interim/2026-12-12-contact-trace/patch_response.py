"""Bound each signed response over Bernstein patches before integrating the gain."""

import numpy as np
from chain_bounds import K
from jump_bounds import force_box, gain
from normal_rational import basis, split
from slip_contraction import ROUND, WEIGHT_DEPTH

DEPTH = 5


def coefficients(depth, index):
    if not 0 <= depth <= WEIGHT_DEPTH or not 0 <= index < 4**depth:
        raise ValueError("invalid patch")
    h, unit = basis()[0]
    for level in reversed(range(depth)):
        h = split()[(index // 4**level) % 4] @ h
    return h, unit * 16**depth


def control_gains(h, response, error):
    if (
        h.shape != (15, 15)
        or response.shape != (15, 3, 25, 2)
        or error.shape != (3, 25, 2)
        or any(x.dtype != object for x in (h, response, error))
        or min(error.flat) < 0
    ):
        raise ValueError("invalid response block")
    signed = (h @ response.reshape(15, 150)).reshape(15, 3, 25, 2)
    pads = abs(h).sum(axis=1)[:, None, None, None] * error
    return np.array(
        [
            [gain(row[:, k], pad[:, k]) for k in range(25)]
            for row, pad in zip(signed, pads, strict=True)
        ],
        object,
    )


def patch_gain(h, response, error):
    return control_gains(h, response, error).max(axis=0)


def operator(support, paired, depth=DEPTH):
    if not support.cells or not 0 <= depth <= WEIGHT_DEPTH:
        raise ValueError("invalid contact support")
    response, error = paired
    counts = {}
    for face, index in support.cells:
        if not 0 <= face < 2 or not 0 <= index < 4**WEIGHT_DEPTH:
            raise ValueError("invalid cell")
        key = (face, index // 4 ** (WEIGHT_DEPTH - depth))
        counts[key] = counts.get(key, 0) + 1
    op = np.zeros((25, 25), object)
    for (face, patch), count in sorted(counts.items()):
        ids = support.ix[face]
        h, unit = coefficients(depth, patch)
        bound = patch_gain(h, response[ids], error)
        high = abs(h).max(axis=0)
        op[ids] += count * np.outer(high, bound)
    den = 2 * 4**WEIGHT_DEPTH * unit**2 * ROUND
    return K * op, den


def enclosure(base, response, support, free, layout, paired, *, area_operator=operator):
    first = support.force(base, free, *layout[:2])
    op, den = area_operator(support, paired)
    box, rate, count = force_box(first, op, den)
    return base + response.apply(box), box, rate, count
