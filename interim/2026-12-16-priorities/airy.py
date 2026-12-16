"""C1 cubic Airy stress function on a centroid split. Tension is positive."""

import math
from fractions import Fraction as Q
from functools import lru_cache

import numpy as np
from scipy import sparse
from slope_limit import TAN, K, grid, solve


@lru_cache(maxsize=1)
def hct():
    """Map 12 local Hermite data to 9 Hessians in reference coordinates."""
    zero = Q(0)
    corners = [(zero, zero), (Q(1), zero), (zero, Q(1))]
    g = (Q(1, 3), Q(1, 3))
    terms = [(i, j) for i in range(4) for j in range(4 - i)]

    def value(e, pt, r=0, s=0):
        a, b = pt
        row = np.full(30, zero, object)
        for k, (i, j) in enumerate(terms):
            if i >= r and j >= s:
                row[10 * e + k] = (
                    math.perm(i, r) * math.perm(j, s) * a ** (i - r) * b ** (j - s)
                )
        return row

    def point(a, b, t):
        return tuple(x * (1 - t) + y * t for x, y in zip(a, b, strict=True))

    eq = []
    targets = []
    samples = []
    for e, a in enumerate(corners):
        b, c = corners[(e + 1) % 3], corners[(e + 2) % 3]
        for j, (r, s) in enumerate(((0, 0), (1, 0), (0, 1))):
            eq.append(value(e, a, r, s))
            targets.append(3 * e + j)
        mid = point(a, b, Q(1, 2))
        eq.append(
            (c[0] - a[0]) * value(e, mid, 1, 0) + (c[1] - a[1]) * value(e, mid, 0, 1)
        )
        targets.append(9 + e)
        # Cubic value and quadratic transverse derivative match along a-G.
        for j in range(4):
            x = point(a, g, Q(j, 3))
            eq.append(value(e, x) - value((e + 2) % 3, x))
            targets.append(None)
        for j in range(3):
            x = point(a, g, Q(j, 2))
            eq.append(value(e, x, 1, 0) - value((e + 2) % 3, x, 1, 0))
            targets.append(None)
        for x in (a, b, g):
            samples.extend([value(e, x, 2, 0), value(e, x, 0, 2), value(e, x, 1, 1)])
    m = np.full((len(eq), 42), zero, object)
    m[:, :30] = eq
    for i, k in enumerate(targets):
        if k is not None:
            m[i, 30 + k] = Q(1)
    for j in range(30):
        pivot = next(i for i in range(j, len(m)) if m[i, j])
        m[[j, pivot]] = m[[pivot, j]]
        m[j] = m[j] / m[j, j]
        for i in range(len(m)):
            if i != j and m[i, j]:
                m[i] -= m[j] * m[i, j]
    if np.any(m[30:] != 0):
        raise ValueError("inconsistent continuity equations")
    a = np.asarray(samples) @ m[:30, 30:]
    den = math.lcm(*(v.denominator for v in a.flat))
    return np.asarray(a * den, dtype=np.int64).reshape(9, 3, 12), den


def boundary(X, T, M):
    edges = np.sort(np.stack([T, np.roll(T, -1, axis=1)], axis=2), axis=2)
    E, idx = np.unique(edges.reshape(-1, 2), axis=0, return_inverse=True)
    ids = np.column_stack(
        [
            (3 * T[:, :, None] + np.arange(3)).reshape(len(T), 9),
            idx.reshape(-1, 3) + 3 * len(X),
        ]
    )
    x, z = X.T
    roof = (z == 10 * M) | (x + 2 * z == 32 * M)
    wall = x == 0
    a, b = X[E].transpose(1, 0, 2)
    mid = a + b
    top = (mid[:, 1] == 20 * M) | (mid[:, 0] + 2 * mid[:, 1] == 64 * M)
    fixed = np.concatenate(
        [np.column_stack([roof, roof | wall, roof]).ravel(), top | (mid[:, 0] == 0)]
    )
    return E, ids, fixed


def fixed_values(X, E, M):
    x = X[:, 0] / M
    p = np.maximum(0, x - 12)
    q = np.column_stack(
        [-100 * x * x + 5 * p**3 / 3, -200 * x + 5 * p**2, np.zeros_like(x)]
    )
    a, b = X[E].transpose(1, 0, 2) / M
    mx = (a[:, 0] + b[:, 0]) / 2
    mxgrad = -200 * mx + 5 * np.maximum(0, mx - 12) ** 2
    return np.concatenate([q.ravel(), -(b[:, 1] - a[:, 1]) * mxgrad])


def operator(n):
    X, T, M = grid(n)
    E, ids, fixed = boundary(X, T, M)
    state = fixed_values(X, E, M)
    # Subtract an interpolated particular potential over the entire domain
    # before optimizing. This avoids cancellation with large boundary values.
    P = X[T] / M
    J = (P[:, 1:] - P[:, :1]).transpose(0, 2, 1)
    inv = np.linalg.inv(J)
    L = np.zeros((len(T), 12, 12))
    for i in range(3):
        L[:, 3 * i, 3 * i] = 1
        L[:, 3 * i + 1 : 3 * i + 3, 3 * i + 1 : 3 * i + 3] = J.transpose(0, 2, 1)
        j = (i + 1) % 3
        k = (i + 2) % 3
        dx = P[:, j] - P[:, i]
        dy = P[:, k] - P[:, i]
        d = (dx * dx).sum(axis=1)
        alpha = (dx * dy).sum(axis=1) / d
        beta = (dx[:, 0] * dy[:, 1] - dx[:, 1] * dy[:, 0]) / d
        L[:, 9 + i, 9 + i] = beta * np.where(T[:, i] < T[:, j], 1.0, -1.0)
        L[:, 9 + i, 3 * i] = -1.5 * alpha
        L[:, 9 + i, 3 * j] = 1.5 * alpha
        for t in (i, j):
            L[:, 9 + i, 3 * t + 1 : 3 * t + 3] = -alpha[:, None] * dx / 4
    H, den = hct()
    ref = ((H.reshape(27, 12) / den) @ L).reshape(len(T), 9, 3, 12)
    bx, cx = inv[:, 0, 0, None, None], inv[:, 1, 0, None, None]
    bz, cz = inv[:, 0, 1, None, None], inv[:, 1, 1, None, None]
    a, b, c = ref[:, :, 0], ref[:, :, 1], ref[:, :, 2]
    xx = bz * bz * a + cz * cz * b + 2 * bz * cz * c
    zz = bx * bx * a + cx * cx * b + 2 * bx * cx * c
    xz = -(bx * bz * a + cx * cz * b + (bx * cz + bz * cx) * c)
    mat = np.stack([(xx + zz) / 2, (xx - zz) / 2, xz], axis=2)
    shape = (27 * len(T), len(state))
    A = sparse.csr_matrix(
        (
            mat.ravel(),
            np.repeat(ids, 27, axis=0).ravel(),
            np.arange(0, shape[0] * 12 + 1, 12),
        ),
        shape=shape,
    )
    A.eliminate_zeros()
    heights = np.stack(
        [
            P[:, :, 1],
            np.roll(P[:, :, 1], -1, axis=1),
            np.repeat(P[:, :, 1].mean(axis=1)[:, None], 3, axis=1),
        ],
        axis=2,
    )
    offset = (A @ state).reshape(-1, 3)
    offset[:, :2] += 10 * heights.reshape(-1, 1) * np.array([1, -1])
    return state, fixed, A[:, ~fixed], offset


def stress(model, F, *, optimizer=solve):
    state, fixed, A, offset = model
    n = len(offset)
    s = TAN / math.hypot(F, TAN)
    factor = np.tile([s, -1, -1], n)
    system = sparse.hstack(
        [
            A.multiply(factor[:, None]),
            sparse.csr_matrix(np.tile([-1.0, 0.0, 0.0], n)[:, None]),
        ]
    )
    right = (np.array([K * s, 0.0, 0.0]) - offset * factor[:3]).ravel()
    c = np.zeros(system.shape[1])
    c[-1] = 1.0
    sol, err = optimizer(system, right, c, 0)
    result = state.copy()
    result[~fixed] += sol[:-1]
    test = offset + (A @ sol[:-1]).reshape(-1, 3)
    peak = np.max(np.linalg.norm(test[:, 1:], axis=1) + s * (test[:, 0] - K))
    return result, err, peak
