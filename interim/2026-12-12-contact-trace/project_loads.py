"""Restrict paired quadrature loads using the actual restricted test functions."""

from fractions import Fraction

import numpy as np
from chain_bounds import up
from first_slip import ATTO
from slip_transfer import ceil_root


def split_row(row, caps, square):
    """Pick a nonnegative integral fraction of the gain for the Euclidean ball.

    Peel off coordinates whose cap would be exceeded at the Cauchy maximizer.
    Only 0 <= z <= row is needed for the proof, so rounding the multiplier is safe.
    """
    if (
        row.ndim != 1
        or caps.shape != row.shape
        or any(
            a.dtype != object or any(type(v) is not int or v < 0 for v in a)
            for a in (row, caps)
        )
        or not isinstance(square, Fraction)
        or square < 0
    ):
        raise ValueError("invalid split")
    if not square:
        return row.copy()
    active = []
    remaining = square
    norm = row @ row
    order = sorted(
        (j for j, v in enumerate(row) if v), key=lambda j: Fraction(caps[j], row[j])
    )
    for j in order:
        if caps[j] ** 2 * norm >= remaining * row[j] ** 2:
            break
        active.append(j)
        remaining -= caps[j] ** 2
        norm -= row[j] ** 2
    z = row.copy()
    if active:
        if remaining <= 0 or norm < 0:
            raise ValueError("invalid active set")
        for j in active:
            z[j] = min(row[j], ceil_root(caps[j] ** 2 * norm / remaining))
    return z


def projected_loads(op, den, prior, radius, witness):
    """Return two independent upper bounds on the 25 constant force terms."""
    if (
        op.shape != (25, 25)
        or prior.shape != (25,)
        or type(den) is not int
        or den <= 0
        or any(
            a.dtype != object or any(type(x) is not int or x < 0 for x in a.flat)
            for a in (op, prior)
        )
        or not isinstance(radius, Fraction)
        or radius < 0
    ):
        raise ValueError("invalid paired loads")
    direct, split = weighted_rows(op, radius, witness)
    history = op @ prior
    return up(history + direct, den), up(history + split, den)


def weighted_rows(op, radius, witness):
    """Unnormalized patch and split bounds for one or more nonnegative rows."""
    if (
        op.ndim != 2
        or op.shape[1] != 25
        or not len(op)
        or op.dtype != object
        or any(type(x) is not int or x < 0 for x in op.flat)
        or not isinstance(radius, Fraction)
        or radius < 0
    ):
        raise ValueError("invalid load rows")
    parts, coefficient = witness
    if (
        not isinstance(coefficient, Fraction)
        or coefficient <= 0
        or (not parts and radius)
    ):
        raise ValueError("invalid quadrature witness")
    matrices = []
    caps = np.zeros(25, object)
    for weight, h in parts:
        if (
            type(weight) is not int
            or weight < 0
            or h.shape != (15, 25)
            or h.dtype != object
            or any(type(x) is not int for x in h.flat)
        ):
            raise ValueError("invalid projected moment error")
        rows = abs(h)
        caps += weight * rows.max(axis=0)
        matrices.append((weight, rows))
    scale = coefficient * ATTO
    num, unit = scale.numerator, scale.denominator
    caps = up(caps * num, unit)
    square = (radius * ATTO) ** 2 / 2
    z = np.array([split_row(row, caps, square) for row in op], object)
    if np.any(z < 0) or np.any(z > op):
        raise ValueError("invalid split remainder")
    gains = np.concatenate([op, op - z])
    n = len(op)
    totals = np.zeros(2 * n, object)
    # For each patch the 15 rows share a single sum-of-norms budget.
    for weight, rows in matrices:
        totals += weight * (gains @ rows.T).max(axis=1)
    projected = up(totals * num, unit)
    ball = np.array([ceil_root(square * (row @ row)) for row in z], object)
    return projected[:n], projected[n:] + ball
