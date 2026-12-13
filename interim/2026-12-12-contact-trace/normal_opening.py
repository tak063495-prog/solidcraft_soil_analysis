"""Integrate positive normal gaps over the two quartic P8 faces, including partial opening."""

from functools import lru_cache

import numpy as np
from slip_area import ROUND_M, chain, patches

ALPHA = np.asarray(chain.face.base.prev.ALPHA)
CORNERS = [np.flatnonzero(row == 4).item() for row in ALPHA.T]
DEPTH = 10


def affine_positive(values):
    """Area fraction above zero and positive part integrated per unit area."""
    low, mid, high = np.sort(values, axis=1).T
    area = np.zeros(len(values))
    volume = np.zeros(len(values))
    inside = (low >= 0) & (high > 0)
    area[inside] = 1.0
    volume[inside] = values[inside].mean(axis=1)
    # One high corner. Intersection fractions give the two edge ratios
    # of the positive triangle. Its vertices have values (h, 0, 0).
    one = (low < 0) & (mid <= 0) & (high > 0)
    h = high[one]
    area[one] = (h / (h - low[one])) * (h / (h - mid[one]))
    volume[one] = h * area[one] / 3
    # Two high corners. Write the complement using the positive edge
    # fractions to avoid subtracting nearly equal quantities.
    two = (low < 0) & (mid > 0)
    a, b, c = -low[two], mid[two], high[two]
    x, y = b / (b + a), c / (c + a)
    area[two] = x + y - x * y
    volume[two] = (b * x + c * y + a * x * y) / 3
    return area, volume


def mixed_leaf(block):
    """Sandwich a quartic by two affine planes from its Bernstein coefficients."""
    vertices = block[:, CORNERS]
    residual = block - vertices @ (ALPHA.T / 4)
    low = vertices + residual.min(axis=1, keepdims=True) - ROUND_M
    high = vertices + residual.max(axis=1, keepdims=True) + ROUND_M
    a, v = affine_positive(low)
    b, w = affine_positive(high)
    return np.column_stack((a, b, v, w))


@lru_cache(maxsize=1)
def operators():
    root, children = patches()
    return root[0], children.reshape(60, 15)


def integrate(coefficients, depth=DEPTH):
    """Rows are the 15 Bernstein coefficients of each half-square parent.

    Return area lower/upper in m² and positive volume lower/upper in m³.
    The small floating-point pad is not directed interval arithmetic.
    """
    if (
        not 0 <= depth <= 12
        or coefficients.shape != (2, 15)
        or not np.isfinite(coefficients).all()
    ):
        raise ValueError("expected two finite degree-four faces and depth 0..12")
    _, children = operators()
    block = coefficients
    total = np.zeros(4)
    units = 0
    for level in range(depth + 1):
        area = 0.5 / 4**level
        lo, hi = block.min(axis=1), block.max(axis=1)
        positive = lo > ROUND_M
        negative = hi < -ROUND_M
        n = int(positive.sum())
        if n:
            # Every degree-four Bernstein basis function has mean 1/15.
            volume = block[positive].mean(axis=1).sum()
            total += area * np.array([n, n, volume - n * ROUND_M, volume + n * ROUND_M])
        mixed = ~(positive | negative)
        final = mixed if level == depth else mixed & (hi <= ROUND_M) & (lo >= -ROUND_M)
        if final.any():
            total += area * mixed_leaf(block[final]).sum(axis=0)
        refine = mixed & ~final
        size = int(refine.sum())
        units += (len(block) - size) * 4 ** (depth - level)
        if not size:
            break
        if size > 100_000:
            raise ValueError("subdivision limit exceeded")
        block = (block[refine] @ children.T).reshape(-1, 15)
    if units != 2 * 4**depth:
        raise ValueError("incomplete coverage")
    return total
