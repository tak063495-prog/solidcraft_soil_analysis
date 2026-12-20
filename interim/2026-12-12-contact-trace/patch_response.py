"""Bound each signed response over Bernstein patches before integrating the gain."""

from fractions import Fraction

import numpy as np
from chain_bounds import K, up
from first_slip import ATTO
from jump_bounds import force_box, gain
from normal_rational import basis, split
from project_loads import projected_loads
from slip_contraction import ROUND, WEIGHT_DEPTH
from slip_transfer import ceil_root

DEPTH = 5


def coefficients(depth, index):
    if not 0 <= depth <= WEIGHT_DEPTH or not 0 <= index < 4**depth:
        raise ValueError("invalid patch")
    h, unit = basis()[0]
    for level in reversed(range(depth)):
        h = split()[(index // 4**level) % 4] @ h
    return h, unit * 16**depth


def control_gains(h, response, error, *, metric=gain):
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
            [metric(row[:, k], pad[:, k]) for k in range(25)]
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


def paired_load_bound(op, den, prior, radius):
    """Separate fixed history errors and the paired quadrature load ball.

    The full force vector contains each tangential error twice, with opposite
    signs. Its squared norm is twice that of the 25 independent pairs.
    """
    if (
        op.shape != (25, 25)
        or prior.shape != (25,)
        or op.dtype != object
        or prior.dtype != object
        or any(type(n) is not int for n in op.flat)
        or any(type(n) is not int for n in prior)
        or min(op.flat) < 0
        or min(prior) < 0
        or type(den) is not int
        or den <= 0
        or not isinstance(radius, Fraction)
        or radius < 0
    ):
        raise ValueError("invalid paired force error")
    squared = (radius * ATTO) ** 2 / 2
    ball = np.array([ceil_root(squared * (row @ row)) for row in op], object)
    return up(op @ prior + ball, den)


def enclosure(
    base,
    response,
    support,
    free,
    layout,
    paired,
    *,
    area_operator=operator,
    box_solver=force_box,
    terms=None,
    audit=None,
):
    first = support.force(base, free, *layout[:2])
    op, den = area_operator(support, paired)
    if terms is not None:
        center = support.force(terms["center"], free, *layout[:2])
        if "projected" in terms:
            signed = terms["projected"]
            if (
                signed.shape != (25,)
                or signed.dtype != object
                or any(type(x) is not int or x < 0 for x in signed)
            ):
                raise ValueError("invalid projected center")
            if audit is not None:
                audit.update(
                    unsigned_center=center.tolist(), projected_center=signed.tolist()
                )
            center = np.minimum(center, signed)
        paired_error = paired_load_bound(op, den, terms["prior"], terms["radius"])
        if "quadrature" in terms:
            projected, split_bound = projected_loads(
                op, den, terms["prior"], terms["radius"], terms["quadrature"]
            )
            if audit is not None:
                audit.update(
                    paired_ball=paired_error.tolist(),
                    paired_projected=projected.tolist(),
                    paired_split=split_bound.tolist(),
                )
            paired_error = np.minimum(paired_error, np.minimum(projected, split_bound))
        if audit is not None:
            audit.update(
                displacement=first.tolist(),
                center=center.tolist(),
                paired=paired_error.tolist(),
            )
        first = np.minimum(first, center + paired_error)
    box, rate, count = box_solver(first, op, den)
    return base + response.apply(box), box, rate, count
