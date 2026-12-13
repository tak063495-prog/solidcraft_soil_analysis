"""Enclose friction updates before vs after Bernstein blending on a closed P4 patch."""

import math

import numpy as np
from sliding_frame import advance, initial
from slip_area import RATIO, ROUND_M

PAD = 1 + 1e-10
JOINT = math.hypot(1, RATIO)


def blend_gap(trial, limit, prior, trace, *, geometry=None):
    """One increment of error for *any* convex blend of a patch's coefficients.

    trial contains the nominal tangential jump minus old coefficient slip.
    prior is a Euclidean error radius on each old slip coefficient. A single
    trace radius contains the two tangential and one normal jump components.
    """
    assert (
        trial.ndim == 3
        and trial.shape[-1] == 2
        and trial.shape[:2] == limit.shape == prior.shape == trace.shape
    )
    assert np.all(prior >= 0) and np.all(trace >= 0) and np.all(limit > RATIO * trace)
    length = np.linalg.norm(trial, axis=2)
    delta = prior + JOINT * trace + ROUND_M
    excess = (length - limit + delta).max(axis=1)
    # By convexity, a blend of sticking pairs is itself sticking.
    mixed = excess >= 0
    result = np.zeros(len(trial))
    if not mixed.any():
        return result
    d = trial[mixed]
    a = limit[mixed]
    reach = prior[mixed] + trace[mixed] + ROUND_M
    pad = RATIO * trace[mixed] + ROUND_M
    direction = d.mean(axis=1)
    size = np.linalg.norm(direction, axis=1)
    direction /= np.maximum(size, 1e-30)[:, None]
    x = np.einsum("bki,bi->bk", d, direction)
    y = np.abs(d[:, :, 0] * direction[:, 1, None] - d[:, :, 1] * direction[:, 0, None])
    xmin = (x - reach).min(axis=1)
    ymax = (y + reach).max(axis=1)
    # Two increments, each bounded by the largest positive trial excess.
    bound = 2 * excess[mixed]
    forward = (size > 1e-29) & (xmin > ROUND_M)
    if forward.any():
        low, high = (
            (x - a - delta[mixed]).min(axis=1),
            (x - a + delta[mixed]).max(axis=1),
        )
        # The gap of the hinge max(0,x-a) and its chord is largest at zero.
        left, right = np.maximum(0, -low), np.maximum(0, high)
        hinge = np.divide(
            left * right, left + right, out=np.zeros_like(left), where=left + right > 0
        )
        # Replacing x/length by one in the radial output gives a nonnegative
        # error bounded by a*y²/(2*x²), also when the hinge straddles zero.
        xfloor = np.where(forward, xmin, 1.0)
        radial = hinge + 0.5 * (a + pad).max(axis=1) * (ymax / xfloor) ** 2
        # A ratio of nonnegative weighted sums lies between the extreme ratios.
        # Tangential multiplier k=(1-a/length)_+ for any blend, including vertices.
        shortest = np.where(forward[:, None], x - reach, 1.0)
        longest = length[mixed] + reach
        kmin = np.maximum(0, 1 - ((a + pad) / shortest).max(axis=1))
        kmax = np.maximum(0, 1 - ((a - pad) / longest).min(axis=1))
        transverse = ymax * np.maximum(0, kmax - kmin)
        assert np.all(kmin[forward] <= kmax[forward] + 1e-12)
        if geometry is not None:
            geometry.update(
                rows=np.flatnonzero(mixed)[forward],
                axes=direction[forward],
                x=xmin[forward],
                y=ymax[forward],
                margin=low[forward],
                radial=radial[forward] * PAD + ROUND_M,
                transverse=transverse[forward] * PAD + ROUND_M,
            )
        bound[forward] = np.minimum(
            bound[forward], np.hypot(radial, transverse)[forward]
        )
    result[mixed] = bound * PAD + ROUND_M
    assert np.isfinite(result).all() and np.all(result >= 0)
    return result


def history(basis, jumps, radii):
    """Blend the 15 projected coefficient histories, carrying both radii."""
    assert basis.ndim == 3 and basis.shape[1:] == (15, 15)
    assert jumps.shape == (len(radii), 15, 3) and len(radii)
    assert np.isfinite(basis).all() and np.isfinite(jumps).all()
    assert np.isfinite(radii).all() and (radii >= 0).all()
    n = len(basis)
    gain = math.sqrt(2) * np.linalg.norm(basis, axis=2) * PAD
    state = initial(n * 15)
    error = np.zeros(n)
    for jump, radius in zip(jumps, radii, strict=True):
        center = basis @ jump
        uncertainty = radius * gain + ROUND_M
        trial = center[:, :, :2] - state[0].reshape(n, 15, 2)
        error += blend_gap(
            trial, -RATIO * center[:, :, 2], state[1].reshape(n, 15), uncertainty
        )
        state = advance(state, center.reshape(-1, 3), uncertainty.ravel())
    # Uniform Bernstein weights integrate to area / 15 on a triangle.
    return (
        state[0].reshape(n, 15, 2).mean(axis=1),
        state[1].reshape(n, 15).mean(axis=1),
        error * PAD,
    )
