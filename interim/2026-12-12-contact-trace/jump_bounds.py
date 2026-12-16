"""Bound the response of paired displacement jumps to tangential force errors."""

import math

import numpy as np
from chain_bounds import K, up
from face_equilibrium import INVERSE, integers, product
from slip_contraction import ROUND


def gain(m, error):
    """Upper bound for ||M_xy||2 + 1.5 ||M_z||2 with entrywise errors."""
    if m.shape != (3, 2) or error.shape != (3, 2) or min(error.flat) < 0:
        raise ValueError("invalid jump matrix")
    (a, b), (c, d) = m[:2].T @ m[:2]
    discr = (a - d) ** 2 + 4 * b * c
    tangential = math.isqrt((a + d + math.isqrt(discr) + 2) // 2) + 1
    tangential += math.isqrt(sum((error[:2] ** 2).flat)) + 1
    normal = math.isqrt(sum((abs(m[2]) + error[2]) ** 2)) + 1
    return tangential + up(3 * normal, 2)


def paired_response(g, layout, verified):
    """Compute a signed solve before taking differences across the seam."""
    free = np.isnan(g.constraint)
    a, unit, matrix = verified
    i, j = [ids[:, None] * 3 + np.arange(3) for ids in layout[:2]]
    force = np.zeros((750, 50))
    force[i[:, :2].ravel(), np.arange(50)] = 1
    force[j[:, :2].ravel(), np.arange(50)] = -1
    if not free[i].all() or not free[j].all():
        raise ValueError("constrained interface")
    guess, h = integers(np.linalg.solve(matrix, force[free]))
    diff = product(a, guess) - force[free].astype(int).astype(object) * (unit * h)
    pad = up(
        abs(diff).max(axis=0) * (2 * INVERSE.numerator * ROUND),
        unit * h * INVERSE.denominator,
    )
    full = np.zeros((750, 50), object)
    full[free] = guess
    response = ((full[i] - full[j]) * ROUND // h).reshape(25, 3, 25, 2)
    error = np.broadcast_to(pad.reshape(25, 2) + 1, (3, 25, 2))
    return response, error


def jumps(g, layout, verified):
    response, error = paired_response(g, layout, verified)
    return np.array(
        [[gain(row[:, k], error[:, k]) for k in range(25)] for row in response], object
    )


def force_box(base, operator, den):
    if (
        base.shape != (25,)
        or operator.shape != (25, 25)
        or base.dtype != object
        or operator.dtype != object
        or den <= 0
        or min(operator.flat) < 0
        or min(base) < 0
    ):
        raise ValueError("invalid contact operator")
    e = base + 1
    # A verified factor close to one may need more than 300 integer iterations.
    # Only the unchanged componentwise inclusion and strict contraction can pass.
    for count in range(1, 3001):
        shift = up(operator @ e, den)
        new = base + 1 + shift
        if np.all(new <= e):
            q = max(up(shift * 10**9, e))
            if q < 10**9:
                return e, q, count
            break
        e = new
    raise ValueError("no invariant contact box")


def enclosure(base, response, support, free, layout, jump):
    # Solve for the 25 pairs of changes in integrated tangential forces,
    # relative to the candidate with the exact prior history fixed.
    first = support.force(base, free, *layout[:2])
    op = K * (support.weights @ jump)
    box, rate, count = force_box(first, op, support.den * ROUND)
    return base + response.apply(box), box, rate, count
