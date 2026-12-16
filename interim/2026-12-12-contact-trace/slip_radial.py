"""Enclose differences of two closed-contact projections in the moving normal frame.

Distances are in units of 2**-40 metres. Directions, sines and ratios use SCALE.
Each pair of arrays is an inclusive, outward-rounded interval on one mesh.
"""

from dataclasses import dataclass

import numpy as np
from slip_disk import disk
from slip_history import counts, outer

SCALE = 1 << 25
# The cone test uses 4(x²+y²) and 9p². Even including the extra
# displacement uncertainty, both fit i64 for |x|,|y|,|p| < 2**29.
COEFFICIENT_LIMIT = 1 << 29


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def hull(a, b):
    return np.minimum(a[0], b[0]), np.maximum(a[1], b[1])


def intersect(a, b):
    lo, hi = np.maximum(a[0], b[0]), np.minimum(a[1], b[1])
    require(np.all(lo <= hi), "empty interval")
    return lo, hi


def far(a):
    return np.maximum(abs(a[0]), abs(a[1]))


def near(a):
    return np.maximum(0, np.maximum(a[0], -a[1]))


def times(a, b):
    """Multiply intervals, one with fixed-point scale. Products fit signed i64."""
    require(max(far(a).max(), far(b).max()) < 1 << 31, "unsafe product")
    ll, lh, hl, hh = a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]
    return (
        np.minimum(np.minimum(ll, lh), np.minimum(hl, hh)) // SCALE,
        (np.maximum(np.maximum(ll, lh), np.maximum(hl, hh)) + SCALE - 1) // SCALE,
    )


def fraction(a, b):
    require(
        b[0].min() > 0 and far(a).max() < 1 << 31 and b[1].max() < 1 << 31,
        "unsafe divisor",
    )
    small = np.where(a[0] >= 0, b[1], b[0])
    large = np.where(a[1] >= 0, b[0], b[1])
    return a[0] * SCALE // small, (a[1] * SCALE + large - 1) // large


def col(a, index):
    return a[0][:, index], a[1][:, index]


def stack(a, b):
    return np.column_stack((a[0], b[0])), np.column_stack((a[1], b[1]))


def span(poly, width):
    return poly.min(-1) - width, poly.max(-1) + width


def radius(p):
    return 3 * p[0] // 2, (3 * p[1] + 1) // 2


def length(a):
    return np.maximum(0, outer(*near(a).T) - 1), outer(*far(a).T)


def decompose(e, v):
    x, y = col(e, 0), col(e, 1)
    a, b = col(v, 0), col(v, 1)
    return add(times(x, a), times(y, b)), sub(times(x, b), times(y, a))


def components(e, x, y):
    c, s = col(e, 0), col(e, 1)
    return stack(sub(times(c, x), times(s, y)), add(times(s, x), times(c, y)))


@dataclass
class Trial:
    direction: tuple
    norm: tuple
    margin: tuple
    slip: tuple


def trial(t, width, prev=None, delta=None):
    """Bound z=t-s_old, e=z/|z| and m=|z|-R before clipping at the new radius."""
    low = t.min(2)
    high = t.max(2) + width
    center = low[:, :2], high[:, :2]
    r = radius((low[:, 2], high[:, 2]))
    require(r[0].min() > 0, "positive compression required")
    if prev is None:
        empty = np.zeros_like(center[0])
        before = empty, empty
    else:
        before = prev.slip
    z = sub(center, before)
    n = length(z)
    require(n[0].min() > 0, "trial direction undefined")
    e = fraction(z, (n[0][:, None], n[1][:, None]))
    e = intersect(e, (-SCALE, SCALE))
    margin = sub(n, r)
    if prev is None:
        # The separate cone check proves zero slip at the prefix.
        return Trial(e, n, intersect(margin, (margin[0], 0)), before)
    dt = span(delta[:, :2], width)
    dr = radius(span(delta[:, 2], width))
    # |E_old+dt|-|E_old| lies between e_old.dt and |dt|.
    grow = decompose(prev.direction, dt)[0][0], length(dt)[1]
    excess = np.minimum(prev.margin[0], 0), np.minimum(prev.margin[1], 0)
    margin = intersect(margin, add(excess, sub(grow, dr)))
    projected = disk(*before, *center, r[0][:, None], r[1][:, None])
    # The slip increment is exactly max(0,m)*e.
    step = times(e, tuple(np.maximum(0, v[:, None]) for v in margin))
    return Trial(e, n, margin, intersect(projected, add(before, step)))


def transfer(old, new, delta, width, x, y):
    """Turn the previous difference into the new frame at the same point."""
    dt = span(delta[:, :2], width)
    # e_new.n_new = e_old.min(n_old,R_old) + dt (vector equality).
    require(np.all(length(dt)[1] < new.norm[0]), "unresolved frame rotation")
    sine = fraction(decompose(old.direction, dt)[1], new.norm)
    require(far(sine).max() < SCALE, "unsafe rotation")
    # With positive cosine, 1-sin^2 <= cos <= 1.
    cosine = SCALE - (far(sine) ** 2 + SCALE - 1) // SCALE, SCALE
    return add(times(cosine, x), times(sine, y)), sub(times(cosine, y), times(sine, x))


def difference(a, b, delta, width, x0, y0, rmax):
    """A radial clamp and a convex tangential update, in path A's trial frame."""
    dt = span(delta[:, :2], width)
    dr = radius(span(delta[:, 2], width))
    tx, ty = decompose(a.direction, dt)
    # cos(theta) >= 0. Bound R_B(1-cos(theta)) by R_B sin(theta)^2.
    require(
        np.all(decompose(a.direction, b.direction)[0][0] > 0),
        "opposed trial directions",
    )
    require(np.all(rmax <= 4 * b.norm[0]), "small trial length")
    dy = sub(ty, y0)
    error = far(dy)
    require(error.max() < 1 << 29, "unsafe angular correction")
    bound = (4 * error**2 + b.norm[0] - 1) // b.norm[0]
    boundary = sub(tx, dr)
    projected = boundary[0] - bound, boundary[1]
    both = (a.margin[0] >= 0) & (b.margin[0] >= 0)
    neither = (a.margin[1] <= 0) & (b.margin[1] <= 0)
    # min(p,q)-min(r,s) lies between p-r and q-s.
    x = tuple(
        np.where(neither, i, np.where(both, j, k))
        for i, j, k in zip(x0, projected, hull(x0, projected), strict=True)
    )
    # The tangential component of A's projected elastic vector is zero.
    beta = fraction(tuple(np.maximum(0, k) for k in b.margin), b.norm)
    y = intersect(add(y0, times(intersect(beta, (0, SCALE)), dy)), hull(y0, ty))
    return x, y


@dataclass
class State:
    a: Trial
    b: Trial
    x: tuple
    y: tuple


def step(current, width, previous=None, state=None):
    """Advance two P4 paths by a provably single, compressed increment."""
    require(
        current.dtype == np.int64
        and current.shape[1:] == (2, 3, 15)
        and 0 < width <= 128
        and current.min() > -COEFFICIENT_LIMIT
        and current.max() + width < COEFFICIENT_LIMIT,
        "invalid coefficients",
    )
    if state is None:
        empty = np.zeros(len(current), dtype=np.int64)
        return State(
            trial(current[:, 0], width),
            trial(current[:, 1], width),
            (empty, empty),
            (empty, empty),
        )
    require(counts(previous, current, width)[0].all(), "multiple projections possible")
    delta = current - previous
    a = trial(current[:, 0], width, state.a, delta[:, 0])
    b = trial(current[:, 1], width, state.b, delta[:, 1])
    x0, y0 = transfer(state.a, a, delta[:, 0], width, state.x, state.y)
    rmax = (3 * (current[:, 1, 2].max(1) + width) + 1) // 2
    x, y = difference(a, b, current[:, 0] - current[:, 1], width, x0, y0, rmax)
    return State(a, b, x, y)
