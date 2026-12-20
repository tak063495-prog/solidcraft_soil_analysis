"""Find active-set boundaries along a load-schedule predictor.

This only restricts trial directions. Every accepted level still has to
satisfy the original plane-strain constitutive law and force balance.
"""

import math

import numpy as np


def limits(trial, dt, plane, factor):
    mean, dev, tau, y = (trial @ plane.BASE.T).T
    r = np.hypot(dev, tau)
    a = plane.TAN / math.hypot(plane.TAN, factor)
    b = 20 / math.hypot(plane.TAN, factor)
    p = np.column_stack((mean + r, mean - r, y))
    order = np.argsort(-p, axis=1)
    hi, mid, lo = np.take_along_axis(p, order, axis=1).T
    dm, dx, dz, dy = (plane.BASE @ dt).transpose(1, 0, 2)
    dr = (dev[:, None] * dx + tau[:, None] * dz) / np.maximum(r[:, None], 1e-12)
    dp = np.stack((dm + dr, dm - dr, dy), axis=1)
    dh, di, dl = np.take_along_axis(dp, order[:, :, None], axis=1).transpose(1, 0, 2)
    f = (1 - a) * hi - (1 + a) * lo - b
    df = (1 - a) * dh - (1 + a) * dl
    live = f > 1e-11
    # Trial yield and the two changes from a single facet to an edge.
    return (
        (f - 1e-11, df),
        (np.where(live, hi - mid - f / 2, np.inf), dh - di - df / 2),
        (np.where(live, mid - lo - f / 2, np.inf), di - dl - df / 2),
        (np.where(live, hi + mid + lo + 3 * b / (2 * a) + 1e-9, np.inf), dh + di + dl),
    )


def imminent(changes, direction, locked):
    candidates = []
    for mode, (value, jac) in enumerate(changes):
        speeds = jac @ direction
        gap = np.full(len(value), np.inf)
        ok = np.isfinite(value) & (abs(speeds) > 1e-7)
        gap[ok] = -value[ok] / speeds[ok]
        gap[gap <= 0] = np.inf
        for j in np.argsort(gap)[:10]:
            if not np.isfinite(gap[j]):
                break
            if (mode, int(j)) not in locked:
                candidates.append((float(gap[j]), mode, int(j), jac[j]))
                break
    return min(candidates, key=lambda x: x[0], default=None)


def restrict(metric, branches, locked, solve):
    if not locked:
        return solve(metric, branches)
    constraints = np.stack([v / np.linalg.norm(v) for v in locked])
    _, s, vt = np.linalg.svd(constraints, full_matrices=True)
    basis = vt[np.count_nonzero(s > 1e-8) :].T
    if not basis.shape[1]:
        return None
    d = solve(basis.T @ metric @ basis, np.asarray(branches) @ basis)
    return basis @ d if d is not None else None
