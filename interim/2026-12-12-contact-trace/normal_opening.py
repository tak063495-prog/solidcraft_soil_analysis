"""Integrate positive normal gaps over the two quartic P8 faces, including partial opening."""

from functools import lru_cache

import numpy as np
from slip_area import ROUND_M, chain, patches

ALPHA = np.asarray(chain.face.base.prev.ALPHA)
CORNERS = [np.flatnonzero(row == 4).item() for row in ALPHA.T]
DEPTH = 10
FACES = np.array(
    [[[0.0, 0.0], [0.0, 1.0], [1.0, 1.0]], [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]]
)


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


def planes(block):
    """Sandwich a quartic by two affine planes from its Bernstein coefficients."""
    vertices = block[:, CORNERS]
    residual = block - vertices @ (ALPHA.T / 4)
    low = vertices + residual.min(axis=1, keepdims=True) - ROUND_M
    high = vertices + residual.max(axis=1, keepdims=True) + ROUND_M
    return low, high


def mixed_leaf(block):
    low, high = planes(block)
    a, v = affine_positive(low)
    b, w = affine_positive(high)
    return np.column_stack((a, b, v, w))


@lru_cache(maxsize=1)
def operators():
    root, children = patches()
    return root[0], children.reshape(60, 15)


def integrate(coefficients, depth=DEPTH, *, moments=False):
    """Rows are the 15 Bernstein coefficients of each half-square parent.

    Return area lower/upper in m² and positive volume lower/upper in m³.
    With moments=True also bound the x and y first moments of positive
    volume in m⁴ on FACES, in the order x lower/upper, y lower/upper.
    The small floating-point pad is not directed interval arithmetic.
    """
    total = np.zeros(4)
    first = np.zeros((2, 2))
    for area, patch, corners, positive in pieces(coefficients, depth, moments):
        if positive:
            n = len(patch)
            # Every degree-four Bernstein basis function has mean 1/15.
            volume = patch.mean(axis=1).sum()
            total += area * np.array([n, n, volume - n * ROUND_M, volume + n * ROUND_M])
            if moments:
                # Integral of lambda_j * B_alpha^4 per unit area is
                # (alpha_j + 1) / (15 * 7) on a triangle.
                barycentric = patch @ ((ALPHA + 1) / 105)
                value = np.einsum("ij,ijk->k", barycentric, corners)
                pad = n * ROUND_M
                first[:, 0] += area * np.maximum(0.0, value - pad)
                first[:, 1] += area * (value + pad)
        else:
            bounds = mixed_leaf(patch)
            total += area * bounds.sum(axis=0)
            if moments:
                # x,y are nonnegative. Bound the unresolved contribution
                # by the coordinate extrema of each individual small cell.
                first[:, 0] += area * (bounds[:, 2] @ corners.min(axis=1))
                first[:, 1] += area * (bounds[:, 3] @ corners.max(axis=1))
    return np.r_[total, first.ravel()] if moments else total


def pieces(coefficients, depth, moments):
    """Yield strictly positive and unresolved leaves, optionally with x,y vertices."""
    if (
        not 0 <= depth <= 12
        or coefficients.shape != (2, 15)
        or not np.isfinite(coefficients).all()
    ):
        raise ValueError("expected two finite degree-four faces and depth 0..12")
    _, children = operators()
    block = coefficients
    if moments:
        vertices = FACES
        # Each child corner inherits the parent's barycentric coordinates.
        child_vertices = children.reshape(4, 15, 15)[:, CORNERS, :] @ (ALPHA / 4)
    units = 0
    for level in range(depth + 1):
        area = 0.5 / 4**level
        lo, hi = block.min(axis=1), block.max(axis=1)
        positive = lo > ROUND_M
        negative = hi < -ROUND_M
        if positive.any():
            yield area, block[positive], vertices[positive] if moments else None, True
        mixed = ~(positive | negative)
        final = mixed if level == depth else mixed & (hi <= ROUND_M) & (lo >= -ROUND_M)
        if final.any():
            yield area, block[final], vertices[final] if moments else None, False
        refine = mixed & ~final
        size = int(refine.sum())
        units += (len(block) - size) * 4 ** (depth - level)
        if not size:
            break
        if size > 100_000:
            raise ValueError("subdivision limit exceeded")
        block = (block[refine] @ children.T).reshape(-1, 15)
        if moments:
            vertices = (child_vertices @ vertices[refine, None]).reshape(-1, 3, 2)
    if units != 2 * 4**depth:
        raise ValueError("incomplete coverage")
