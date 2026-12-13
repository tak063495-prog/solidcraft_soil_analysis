"""Condense the P4 bulk and differentiate the C-02 horizontal friction update."""

import numpy as np
from normal_paths import KN
from traction_replay import material

KT = 2e5
MU = 0.3


def condense(g, clock, u, ids, other):
    """Condense all free coordinates onto 25 relative seam displacements."""
    free = np.isnan(g.constraint)
    n = np.full(750, -1)
    n[free] = np.arange(free.sum())
    a, b = (n.reshape(-1, 3)[side].ravel() for side in (ids, other))
    if (
        free.sum() != 600
        or min(a.min(), b.min()) < 0
        or len(np.unique(np.r_[a, b])) != 150
    ):
        raise ValueError("expected two disjoint free seam faces")
    eye = np.eye(free.sum())
    jump = eye[a] - eye[b]
    k = g.k[np.ix_(free, free)]
    v = np.linalg.solve(k, jump.T)
    compliance = jump @ v
    stiff = np.linalg.solve(compliance, np.eye(75))
    lift = v @ stiff
    np.testing.assert_allclose(jump @ lift, np.eye(75), atol=2e-13, rtol=0)
    np.testing.assert_allclose(k @ lift, jump.T @ stiff, atol=5e-8, rtol=0)
    fac = np.where(clock[:, 0] == 0, clock[:, 1], 1.0)
    load = (1 - fac[:, None]) * g.initial + fac[:, None] * g.load
    scale = np.maximum(1.0, np.linalg.norm(load, axis=1))
    # Only the prescribed displacements enter the external loading.
    rhs = load[:, free] - g.initial[free] - u[:, ~free] @ g.k[np.ix_(free, ~free)].T
    particular = np.linalg.solve(k, rhs.T).T.copy()
    return free, stiff, lift, jump, particular, particular @ jump.T, scale, load


def local_derivative(old, x, tau, counts):
    """d(shear stress)/d(current jump), with the incoming traction held fixed."""
    derivative = np.zeros((len(x), 2, 3))
    keep = x[:, 2] <= 0
    if not np.any(keep):
        return derivative
    start = old[keep]
    cur = x[keep]
    inc = cur[:, :2] - start[:, :2]
    a, b = start[:, 2], cur[:, 2]
    closing = a > 0
    f = np.ones(len(cur))
    df = np.zeros(len(cur))
    f[closing] = -b[closing] / (a[closing] - b[closing])
    df[closing] = -a[closing] / (a[closing] - b[closing]) ** 2
    trial = tau[keep] + KT * f[:, None] * inc
    length = np.hypot(trial[:, 0], trial[:, 1])
    radius = -MU * KN * b
    move = length > radius
    diag = KT * f
    grad = derivative[keep]
    grad[:, 0, 0] = grad[:, 1, 1] = diag
    grad[:, :, 2] = KT * df[:, None] * inc
    if np.any(move):
        d = trial[move] / length[move, None]
        coeff = radius[move] / length[move]
        proj = coeff[:, None, None] * (np.eye(2) - d[:, :, None] * d[:, None, :])
        grad[move] = proj @ grad[move]
        grad[move, :, 2] -= MU * KN * d
    derivative[keep] = grad
    multi = keep & (counts > 1)
    if np.any(multi):
        derivative[multi] = difference(old[multi], x[multi], tau[multi], counts[multi])
    return derivative


def difference(old, x, tau, counts, h=2e-9):
    result = np.empty((len(x), 2, 3))
    for j, offset in enumerate(np.eye(3) * h):
        plus = material(old, x + offset, tau, counts)[0]
        minus = material(old, x - offset, tau, counts)[0]
        result[:, :, j] = (plus[:, :2] - minus[:, :2]) / (2 * h)
    return result


def tangent(stiff, shape, w, local, normal):
    """Add a generally nonsymmetric contact tangent to the condensed bulk."""
    jac = stiff.copy()
    for i in range(2):
        for j in range(3):
            coeff = w * local[:, i, j]
            if np.any(coeff):
                jac[i::3, j::3] += shape.T @ (coeff[:, None] * shape)
    jac[2::3, 2::3] += KN * normal
    return jac
