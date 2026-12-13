"""Consistent normal nodal forces on the two quartic faces of the P8 seam."""

import math

import numpy as np
from normal_opening import ALPHA, ROUND_M, affine_positive, operators, pieces, planes
from pressure_clip import MULTIPLIER, partial_triangles
from spatial import quadrature

# The 25-point positive rule is exact for a product of two quartics:
# the Duffy substitution gives degree <=9 in u and <=8 in v.
WEIGHT, LAMBDA, _ = quadrature(5)
ROOT = operators()[0]
# An unresolved nonnegative pressure mass multiplies a convex combination
# of the rows of ROOT. This also accounts for negative Lagrange shapes.
SHAPE_NORM = float(np.linalg.norm(ROOT, axis=1).max())


def full_matrix():
    """Mean products B_i^4 B_j^4, then change the test basis to nodal P4."""
    exponents = ALPHA[:, None, :] + ALPHA[None, :, :]
    factorial = np.asarray([math.factorial(i) for i in range(9)])
    mean = (
        np.outer(MULTIPLIER, MULTIPLIER)
        * factorial[exponents].prod(axis=2)
        * 2
        / math.factorial(10)
    )
    return mean @ ROOT


MASS = full_matrix()


def accumulate(out, coeff, corners, areas):
    """Integrate the unmodified quartic over disjoint compressed triangles."""
    if len(corners) == 0:
        return
    x, y = corners.transpose(2, 0, 1)
    # Both parent diagonals run from (0,0) to (1,1); child triangles are
    # chosen before clipping, so none can cross the common diagonal.
    vertices = np.stack([1 - np.maximum(x, y), np.abs(x - y), np.minimum(x, y)], axis=2)
    side = (x - y).sum(axis=1) > 0
    for f in range(2):
        mask = side == f
        if not mask.any():
            continue
        lam = (LAMBDA @ vertices[mask]).reshape(-1, 3)
        powers = np.array([np.ones_like(lam), lam, lam * lam, lam**3, lam**4])
        bern = (
            np.stack(
                [
                    powers[i, :, 0] * powers[j, :, 1] * powers[k, :, 2]
                    for i, j, k in ALPHA
                ],
                axis=1,
            )
            * MULTIPLIER
        )
        values = (bern @ coeff[f]).reshape(-1, len(WEIGHT))
        if values.min() < -ROUND_M:
            raise ValueError("negative pressure on clipped patch")
        out[f] += ((areas[mask, None] * WEIGHT * values).ravel() @ bern) @ ROOT


def integrate_load(coefficients, depth=7, *, whole_pad=False):
    """Integrate both faces with compression positive, before multiplying by kn.

    Return the 2 x 15 signed nodal contributions and an upper estimate for
    omitted positive mass in m³, including the same floating pad as the
    pressure envelope. The pad is not directed interval arithmetic.
    """
    coeff = np.asarray(coefficients, dtype=float)
    if (
        coeff.shape != (2, 15)
        or not np.isfinite(coeff).all()
        or type(depth) is not int
        or not 0 <= depth <= 10
    ):
        raise ValueError("expected two finite quartic faces and depth 0..10")
    if coeff.min() > ROUND_M:
        return 0.5 * coeff @ MASS, ROUND_M
    out = np.zeros((2, 15))
    if coeff.max() < -ROUND_M:
        return out, 0.0
    # A patch known to be open remains at zero for either sign of the
    # perturbation. On the uncertain strip the plane gap already includes
    # both pads. Keep a whole-square option for the initial conservative run.
    uncertainty = ROUND_M if whole_pad else 0.0
    for area, block, xy, full in pieces(coeff, depth, True):
        if full:
            if not whole_pad:
                uncertainty += area * len(block) * ROUND_M
            accumulate(out, coeff, xy, np.full(len(xy), area))
            continue
        low, high = planes(block)
        inside, _ = affine_positive(low)
        possible, _ = affine_positive(high)
        if not whole_pad:
            uncertainty += area * float(inside.sum()) * ROUND_M
        delta = (high - low).max(axis=1)
        uncertainty += area * float(
            delta @ (np.maximum(possible - inside, 0.0) + 1e-14)
        )
        complete = (low.min(axis=1) >= 0) & (low.max(axis=1) > 0)
        accumulate(out, coeff, xy[complete], np.full(int(complete.sum()), area))
        for ids, tri, fraction in partial_triangles(low):
            accumulate(out, coeff, tri @ xy[ids], area * fraction)
    return out, uncertainty


def assemble(local, indices):
    """Sum face contributions at shared nodes, including the common edge."""
    if (
        local.shape != (2, 15)
        or not np.isfinite(local).all()
        or indices.shape != local.shape
        or indices.dtype.kind not in "iu"
        or any(len(np.unique(row)) != 15 for row in indices)
        or not np.array_equal(np.unique(indices), np.arange(25))
    ):
        raise ValueError("invalid P8 seam layout or force")
    return np.bincount(indices.ravel(), weights=local.ravel(), minlength=25)


def distance(load, sample, radius):
    """Bracket the error norm, then divide by bounds on the continuous norm."""
    if not (
        load.shape == sample.shape == (25,)
        and np.isfinite(load).all()
        and np.isfinite(sample).all()
        and math.isfinite(radius)
        and radius >= 0
    ):
        raise ValueError("invalid load comparison")
    gap = float(np.linalg.norm(load - sample))
    size = float(np.linalg.norm(load))
    low, high = max(0.0, gap - radius), gap + radius
    return (
        low,
        high,
        low / (size + radius) if size > radius else None,
        high / (size - radius) if size > radius else None,
    )


def adaptive_load(
    coefficients, indices, *, target=1e-3, depths=(0, 2, 4, 6, 8, 10), whole_pad=False
):
    """Stop by a bound on the assembled load itself, independent of Q6."""
    if not math.isfinite(target) or target <= 0 or not depths:
        raise ValueError("invalid target or depth schedule")
    previous = -1
    for depth in depths:
        if type(depth) is not int or depth <= previous or depth > 10:
            raise ValueError("invalid depth schedule")
        previous = depth
    for depth in depths:
        local, mass = integrate_load(coefficients, depth, whole_pad=whole_pad)
        load = assemble(local, indices)
        radius = mass * SHAPE_NORM
        size = float(np.linalg.norm(load))
        bound = radius / (size - radius) if size > radius else None
        if radius == 0 or (bound is not None and bound <= target):
            break
    return load, radius, depth, bound
