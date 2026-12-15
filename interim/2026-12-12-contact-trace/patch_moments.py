"""Integrate Bernstein majorants over exactly the occupied descendant cells."""

from functools import lru_cache
from math import factorial

import numpy as np
from jump_bounds import gain
from normal_rational import POWERS, factorials, split
from patch_response import DEPTH, ROUND, WEIGHT_DEPTH, K, coefficients, control_gains

DEN = factorial(10)


@lru_cache(maxsize=1)
def gram():
    # Mean products of the fifteen Bernstein basis functions, times 10!.
    return np.array(
        [
            [
                2
                * factorials(tuple(x + y for x, y in zip(a, b, strict=True)))
                * (24 // factorials(a))
                * (24 // factorials(b))
                for b in POWERS
            ]
            for a in POWERS
        ],
        object,
    )


@lru_cache(maxsize=1024)
def occupied(depth, mask):
    if not 0 <= depth <= WEIGHT_DEPTH or mask <= 0 or mask.bit_length() > 4**depth:
        raise ValueError("invalid subtriangle mask")
    # Each level contributes four children, each restriction divides by 16.
    if mask.bit_count() == 4**depth:
        return gram() * 1024**depth
    result = np.zeros((15, 15), object)
    size = 4 ** (depth - 1)
    for i, op in enumerate(split()):
        bits = (mask >> (size * i)) & ((1 << size) - 1)
        if bits:
            result += op.T @ occupied(depth - 1, bits) @ op
    return result


def grouped_cells(support, depth):
    if not support.cells or not 3 <= depth <= WEIGHT_DEPTH:
        raise ValueError("invalid support")
    delta = WEIGHT_DEPTH - depth
    groups = {}
    for face, index in support.cells:
        if not 0 <= face < 2 or not 0 <= index < 4**WEIGHT_DEPTH:
            raise ValueError("invalid support cell")
        patch, loc = divmod(index, 4**delta)
        key = (face, patch)
        groups[key] = groups.get(key, 0) | (1 << loc)
    return delta, groups


def operator(support, paired, depth=DEPTH, *, metric=gain):
    delta, groups = grouped_cells(support, depth)
    response, error = paired
    op = np.zeros((25, 25), object)
    for (face, patch), mask in sorted(groups.items()):
        ids = support.ix[face]
        h, unit = coefficients(depth, patch)
        bounds = control_gains(h, response[ids], error, metric=metric)
        op[ids] += abs(h).T @ occupied(delta, mask) @ bounds
    den = 2 * 4**WEIGHT_DEPTH * 16 ** (2 * delta) * DEN * unit**2 * ROUND
    return K * op, den
