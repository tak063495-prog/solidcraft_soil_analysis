"""Verify a local contraction in free nodal displacements at step 830."""

import math
from fractions import Fraction

import numpy as np
from contact_travel import coefficients
from face_equilibrium import INVERSE, integers, interface, operator, product
from normal_rational import CORNERS, basis, split

BOX = Fraction(1, 10**9)
WEIGHT_DEPTH = 8
ROUND = 1 << 56


def compliance(g, layout):
    """Bound the solution to each paired unit load, including solve errors."""
    free = np.isnan(g.constraint)
    rows, unit = operator(g, *layout, True)
    a = rows[:, free]
    matrix = np.asarray(a, float) / unit
    ids, _, _ = interface(*layout)
    directions = ids.reshape(2, 25, 3)[:, :, :2].reshape(2, 50)
    force = np.zeros((750, 50))
    j = np.arange(50)
    force[directions[0], j] = 1
    force[directions[1], j] = -1
    exact = force[free].astype(int).astype(object)
    guess, h = integers(np.linalg.solve(matrix, force[free]))
    diff = product(a, guess) - exact * (unit * h)
    # A^{-1} has infinity norm at most 1/200. Bound each coefficient of
    # X=A^{-1}D^T on tangential jumps by its estimate plus a column bound.
    pad = abs(diff).max(axis=0)
    den = unit * h * INVERSE.denominator
    bound = abs(guess) * (unit * INVERSE.denominator) + pad * INVERSE.numerator
    upper = (bound * ROUND + den - 1) // den
    return (a, unit, matrix), upper.reshape(600, 25, 2)


def cover(p, d, ix, radius, depth):
    """Outward bound on integral |N_i| sum_j |N_j| over possible sliding."""
    if not (0 <= depth <= 10 and isinstance(radius, Fraction) and radius >= 0):
        raise ValueError("invalid neighborhood")
    root, m = basis()[0]
    weights = np.zeros(25, dtype=object)
    active = 0
    witness = False

    # v in a box around the given displacement. Every jump coefficient on
    # each child is a linear form in the two vectors of face nodal values.
    def visit(t, h, nodes, level):
        nonlocal active, witness
        x, y, z = t.T * (m * radius.denominator)
        err = abs(h).sum(axis=1) * (2 * d * radius.numerator)
        if min(z - err) <= 0:
            raise ValueError("compression not guaranteed")
        if np.all(
            9 * (z - err) ** 2 >= 4 * ((abs(x) + err) ** 2 + (abs(y) + err) ** 2)
        ):
            return
        margin = (
            4 * (np.maximum(0, abs(x) - err) ** 2 + np.maximum(0, abs(y) - err) ** 2)
            - 9 * (z + err) ** 2
        )
        if margin[CORNERS].max() > 0:
            witness = True
        if level == depth:
            high = abs(h).max(axis=0)
            weights[nodes] += high * sum(high)
            active += 1
            return
        for op in split():
            visit(op @ t, op @ h, nodes, level + 1)

    for face, nodes in zip(p, ix, strict=True):
        visit(face.T, root, nodes, 0)
    return weights, 2 * 4**depth * (m * 16**depth) ** 2, active, witness


def width(a, b, layout, prior_radius):
    before, d, _ = coefficients(a, *layout)
    after, f, _ = coefficients(b, *layout)
    delta = after * d - before * f
    root, m = basis()[0]
    spread = (BOX + prior_radius) * 2 * max(abs(root).sum(axis=1)) / m
    upper = abs(delta) * spread.denominator + (d * f * spread.numerator)
    if (
        max((upper * upper).sum(axis=1).flat) * 20000**2
        >= (d * f * spread.denominator) ** 2
    ):
        raise ValueError("unverified material width")
    return after, f


def contract(p, den, ix, x):
    w, d, count, witness = cover(p, den, ix, BOX, WEIGHT_DEPTH)
    if not witness:
        raise ValueError("missing strict sliding witness")
    # |delta s| <= |delta t| + 1.5 |delta p|, giving
    # 2 (sqrt(2)+1.5) < 6 times the displacement norm and the shape sum.
    upper = Fraction(6 * 200000 * max(x.sum(axis=2) @ w), ROUND * d)
    rate = math.ceil(upper * 10**6)
    if not 0 <= rate < 10**6:
        raise ValueError("contraction not verified")
    return {"depth": WEIGHT_DEPTH, "possible_cells": count, "factor_ppm": rate}


def step_bound(verified, x, residual):
    """Bound the infinity norm of A^{-1} times the continuous residual."""
    a, unit, matrix = verified
    values, q, radius, _ = residual
    guess = np.linalg.solve(matrix, np.asarray(values, float) / q)
    exact, h = integers(guess)
    defect = product(a, exact[:, None])[:, 0] * q - values * (unit * h)
    linear = Fraction(max(abs(exact)), h) + INVERSE * Fraction(
        max(abs(defect)), unit * h * q
    )
    # The error is a paired contact load D^T f with ||f||2 <= radius/sqrt(2).
    norm2 = max((x * x).sum(axis=(1, 2)))
    gain = Fraction(math.isqrt(norm2 // 2) + 1, ROUND)
    return guess, linear + gain * radius


def enclosure(step, factor_ppm):
    if not 0 <= factor_ppm < 10**6 or step < 0:
        raise ValueError("invalid contraction data")
    radius = step * Fraction(10**6, 10**6 - factor_ppm)
    if radius > BOX:
        raise ValueError("box not invariant")
    return radius
