"""Carry a transverse interpolation-error bound through repeated projections."""

import math

import numpy as np
from coefficient_gap import PAD, blend_gap
from sliding_frame import advance, initial
from slip_area import RATIO, ROUND_M


def enclose(old, trial, limit, prior, trace):
    gap, axes, cross = old
    assert (gap >= cross).all() and (cross >= 0).all()
    geometry = {}
    increment = blend_gap(trial, limit, prior, trace, geometry=geometry)
    total = (gap + increment) * PAD
    updated = axes.copy()
    transverse = total.copy()
    if not geometry:
        return total, updated, transverse
    # The projection derivative on a sliding segment is tangential with
    # operator norm at most one. On a sticking segment it is the identity.
    ix = geometry["rows"]
    size = gap[ix]
    x = geometry["x"] - size
    beta = np.ones_like(x)
    np.divide(geometry["y"] + size, x, out=beta, where=x > 0)
    beta = np.minimum(1.0, beta * PAD)
    n = geometry["axes"]
    previous = axes[ix]
    updated[ix] = n
    turn = np.abs(previous[:, 0] * n[:, 1] - previous[:, 1] * n[:, 0])
    rotated = np.minimum(size, cross[ix] + turn * size + ROUND_M)
    tilt = beta * size
    q = (rotated + tilt + geometry["transverse"]) * PAD + ROUND_M
    # Only remove the old axial component if the entire segment slides.
    sliding = geometry["margin"] > size + ROUND_M
    affected = ix[sliding]
    new = np.hypot(q, geometry["radial"] + tilt) * PAD + ROUND_M
    total[affected] = np.minimum(total[affected], new[sliding])
    transverse[ix] = np.minimum(q, total[ix])
    return total, updated, transverse


def history(basis, jumps, radii, keep):
    assert basis.shape == (len(basis), 15, 15)
    assert jumps.shape == (len(radii), 15, 3) and 0 < keep <= len(radii)
    assert np.all(radii >= 0) and np.isfinite(jumps).all() and np.isfinite(basis).all()
    n = len(basis)
    gain = math.sqrt(2) * np.linalg.norm(basis, axis=2) * PAD
    state = initial(n * 15)
    frame = initial(n)[1:]
    result = []
    for i, (jump, radius) in enumerate(zip(jumps, radii, strict=True)):
        center = basis @ jump
        uncertainty = radius * gain + ROUND_M
        trial = center[:, :, :2] - state[0].reshape(n, 15, 2)
        frame = enclose(
            frame, trial, -RATIO * center[:, :, 2], state[1].reshape(n, 15), uncertainty
        )
        state = advance(state, center.reshape(-1, 3), uncertainty.ravel())
        if i >= len(radii) - keep:
            result.append(
                np.column_stack(
                    [
                        state[0].reshape(n, 15, 2).mean(axis=1),
                        state[1].reshape(n, 15).mean(axis=1),
                        frame[0],
                    ]
                )
            )
    return np.stack(result)
