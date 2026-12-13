"""Exact P4 normal contact loads for sign-definite faces at saved displacements."""

import math
from fractions import Fraction
from functools import lru_cache

import numpy as np

POWERS = [(i, j, 4 - i - j) for i in range(5) for j in range(5 - i)]
CORNERS = [i for i, alpha in enumerate(POWERS) if 4 in alpha]
VERTICES = [(2, 0, 0), (0, 2, 0), (0, 0, 2)]
A, B, C = VERTICES
D, E, F = (1, 1, 0), (0, 1, 1), (1, 0, 1)
CHILDREN = [(A, D, F), (D, B, E), (F, E, C), (D, E, F)]


def product(forms):
    """Expand a product of four linear forms in homogeneous coordinates."""
    poly = {(0, 0, 0): 1}
    for form in forms:
        result = {}
        for power, value in poly.items():
            for j, scale in enumerate(form):
                if scale:
                    new = list(power)
                    new[j] += 1
                    key = tuple(new)
                    result[key] = result.get(key, 0) + value * scale
        poly = result
    return [poly.get(p, 0) for p in POWERS]


def factorials(p):
    return math.prod(math.factorial(k) for k in p)


def as_integer(matrix):
    den = math.lcm(*(x.denominator for x in matrix.flat))
    return np.array([int(x * den) for x in matrix.flat], dtype=object).reshape(
        matrix.shape
    ), den


@lru_cache(maxsize=1)
def basis():
    # L_alpha = product_j binomial(4 lambda_j, alpha_j).
    raw = np.array(
        [
            [
                Fraction(c, factorials(alpha))
                for c in product(
                    [
                        tuple(4 * (i == j) - k for i in range(3))
                        for j, power in enumerate(alpha)
                        for k in range(power)
                    ]
                )
            ]
            for alpha in POWERS
        ],
        dtype=object,
    ).T
    # Integral over a reference triangle of area 1/2.
    integral = np.array(
        [
            [
                Fraction(
                    factorials([x + y for x, y in zip(a, b, strict=True)]),
                    math.factorial(10),
                )
                for a in POWERS
            ]
            for b in POWERS
        ],
        dtype=object,
    )
    mass = raw.T @ integral @ raw
    bernstein = np.array(
        [raw[i] * Fraction(factorials(a), 24) for i, a in enumerate(POWERS)],
        dtype=object,
    )
    return as_integer(bernstein), as_integer(mass)


@lru_cache(maxsize=1)
def split():
    # Evaluate the polar form at each child's vertices. Denominator 2^4
    # is common to every coefficient and irrelevant for a sign test.
    return np.array(
        [
            [
                product(
                    [v for n, v in zip(alpha, vertices, strict=True) for _ in range(n)]
                )
                for alpha in POWERS
            ]
            for vertices in CHILDREN
        ],
        dtype=object,
    )


def classify(coeff, depth=6):
    """Use convex hulls to prove a sign, vertices to witness both signs."""
    if coeff.shape != (2, 15) or coeff.dtype != object or not 0 <= depth <= 8:
        raise ValueError("expected two exact integer quartics and a bounded depth")
    positive = negative = False
    for level in range(depth + 1):
        corners = coeff[:, CORNERS]
        positive |= bool(corners.max() > 0)
        negative |= bool(corners.min() < 0)
        if positive and negative:
            return "partial", level
        low, high = coeff.min(axis=1), coeff.max(axis=1)
        nonnegative = low >= 0
        nonpositive = high <= 0
        positive |= bool((nonnegative & (high > 0)).any())
        negative |= bool((nonpositive & (low < 0)).any())
        if positive and negative:
            return "partial", level
        uncertain = ~(nonnegative | nonpositive)
        if not uncertain.any():
            return (
                "compression" if positive else "open" if negative else "zero"
            ), level
        if level < depth:
            coeff = (coeff[uncertain] @ split().transpose(0, 2, 1)).reshape(-1, 15)
    return "undecided", depth


def dyadic(values):
    """Common denominator for finite binary64 inputs, before subtraction."""
    pairs = [float(x).as_integer_ratio() for x in values]
    den = max(d for _, d in pairs)
    return np.array([n * (den // d) for n, d in pairs], dtype=object), den


def normal(upper, lower, indices, *, depth=6):
    """Return compression-positive kN as a vector of integers / denominator."""
    if (
        upper.shape != (25,)
        or lower.shape != (25,)
        or not np.isfinite([upper, lower]).all()
        or indices.shape != (2, 15)
        or indices.dtype.kind not in "iu"
        or not np.array_equal(np.unique(indices), np.arange(25))
        or any(len(set(row)) != 15 for row in indices)
    ):
        raise ValueError("expected finite P4 interface values at 25 node pairs")
    values, den = dyadic(np.r_[upper, lower])
    gaps = (values[25:] - values[:25])[indices]
    (root, _), (mass, q) = basis()
    kind, level = classify(gaps @ root.T, depth)
    if kind in ("partial", "undecided"):
        return kind, level, None
    vector = np.zeros(25, dtype=object)
    if kind == "compression":
        local = (gaps @ mass.T) * 10**6
        np.add.at(vector, indices.ravel(), local.ravel())
    return kind, level, (vector, den * q)


def error_atto(exact, computed):
    """Upper bound for the two opposite forces in 10^-18 kN, via integer sqrt."""
    if computed.shape != (25,) or not np.isfinite(computed).all():
        raise ValueError("expected 25 finite nodal forces")
    numer, den = exact
    approx, unit = dyadic(computed)
    delta = numer * unit - approx * den
    square = 2 * sum(x * x for x in delta) * 10**36
    scale = (unit * den) ** 2
    floor = math.isqrt(square // scale)
    return floor + int(floor**2 * scale < square)
