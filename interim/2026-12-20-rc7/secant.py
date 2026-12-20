"""Secant of closed Coulomb contact in displacement units."""

import numpy as np

KT = 2e5
KN = 1e6
RATIO = 1.5


def norm(q):
    return np.linalg.norm(q, axis=1)


def outer(a, b):
    return a[:, :, None] * b[:, None, :]


def advance(jump, old_slip):
    if (
        not np.isfinite(jump).all()
        or not np.isfinite(old_slip).all()
        or np.any(jump[:, 2] >= 0)
    ):
        raise ValueError("requires continuously closed contact")
    trial = jump[:, :2] - old_slip
    length = norm(trial)
    unit = np.divide(
        trial, length[:, None], where=length[:, None] > 0, out=np.zeros_like(trial)
    )
    margin = length + RATIO * jump[:, 2]
    excess = np.maximum(margin, 0.0)
    new = old_slip + excess[:, None] * unit
    force = np.column_stack((KT * (jump[:, :2] - new), KN * jump[:, 2]))
    return new, force, (trial, unit, length, margin, excess)


def secant(a, b):
    """Map differences in (tangential jump - prior slip, normal jump)
    to the current slip-increment difference, including stick/slide changes.
    This is a symmetric-in-the-endpoints decomposition, not a tangent.
    """
    x, u, r, f, p = a
    y, v, s, g, q = b
    avg = (r + s) / 2
    bisector = (u + v) / 2
    w = np.divide(
        x + y, (2 * avg)[:, None], where=avg[:, None] > 0, out=np.zeros_like(x)
    )
    live = (f > 0) & (g > 0)
    h = np.divide(p - q, f - g, out=live.astype(float), where=f != g)
    h[live] = 1
    rate = np.divide(p + q, 2 * avg, where=avg > 0, out=np.zeros_like(p))
    jac = np.empty((len(r), 2, 3))
    jac[:, :, :2] = rate[:, None, None] * (np.eye(2) - outer(bisector, w)) + h[
        :, None, None
    ] * outer(bisector, w)
    jac[:, :, 2] = RATIO * h[:, None] * bisector
    return jac
