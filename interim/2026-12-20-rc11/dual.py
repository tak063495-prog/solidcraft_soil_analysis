"""Bound paired forcing in a common output direction using integer arithmetic."""

from fractions import Fraction
from math import isqrt

import numpy as np
from blocks import B, up

# isort: split
from verify_tail import SCALE, ceil_root, compare, norms, suggest, unit_response


def majorant(matrix, weights, radii, square):
    """Support of independent pair disks plus one shared quadrature ball.

    For a unit output direction n, the support is
      sum r_j |A_j.T n| + sqrt(square) |A.T n|.
    Apply weighted Cauchy with weights r_j s_j and s0, where s_j
    bounds the jth block norm and s0 bounds the last summand. Round
    the nonnegative multipliers of the Gram matrices upwards.
    """
    if min(radii) < 0 or square < 0 or matrix.shape != (2 * len(radii),) * 2:
        raise ValueError("wrong load box")
    prec = SCALE**3
    result = []
    for row, s in zip(matrix.reshape(len(radii), 2, -1), weights, strict=True):
        cap = ceil_root(square * (s @ s))
        upper = s @ radii + cap
        if upper == 0:
            result.append(0)
            continue
        multipliers = up(prec * radii, np.maximum(1, s))
        if cap:
            multipliers += up(prec * square.numerator, cap * square.denominator)
        gram = (row * np.repeat(multipliers, 2)) @ row.T
        a, b, d = gram[0, 0], gram[0, 1], gram[1, 1]
        delta = (a - d) ** 2 + 4 * b * b
        length = isqrt(delta)
        lam = (a + d + length + (length * length < delta) + 1) // 2
        result.append(min(upper, ceil_root(Fraction(lam * upper, prec))))
    return np.asarray(result, object)


def orient(matrix):
    n = len(matrix) // 2
    return matrix.reshape(n, 2, n, 2).transpose(0, 3, 2, 1).reshape(2 * n, 2 * n)


def box_gain(parts, prior, center, square):
    C, E, D, F = [np.asarray(x, object) for x in parts]
    C, D = orient(C), orient(D)
    eye = np.eye(len(C), dtype=int).astype(object) * SCALE
    radii = prior + center
    results = []
    for sign in (1, -1):
        A = eye - sign * C
        P = suggest(A)
        op, left = compare(sign * C, E, P)
        rhs = up(majorant(P, left, radii, square), SCALE)
        x = unit_response(op, rhs)
        if x is None or np.any(SCALE * x < op @ x + SCALE * rhs):
            raise ValueError("no verified enclosure")
        output = D @ P
        direct = norms(output)
        rem = norms(D @ (SCALE * eye - P @ A)) + direct @ E + F * SCALE**2
        bound = up(
            B * (SCALE * majorant(output, direct, radii, square) + rem @ x), SCALE**3
        )
        results.append(np.minimum(bound, up(B * ((norms(D) + F) @ x), SCALE)))
    return np.maximum(*results)
