"""Integrate the signed radial derivative over patches certain to be sliding."""

import numpy as np
from chain_bounds import up
from coupled_gain import root
from direction_bound import BITS as B

sqrt_up = np.frompyfunc(root, 1, 1)


def definite(q, err):
    # If slip occurred earlier, positive increments and decreasing
    # radii guarantee continued sliding. Otherwise the trial equals t.
    x, y, p = q[-1]
    return (
        min(x - err) > 0
        and min(y - err) > 0
        and 4 * (min(x - err) ** 2 + min(y - err) ** 2) > 9 * max(p + err) ** 2
    )


def linear_part(m, pad, vertices, r, s, loss):
    # Hold the unit direction e fixed at a rational center c=(a,b)/B.
    # c need not itself be a unit vector.  All four corners enclose e.
    a, b = [(min(v) + max(v)) // 2 for v in zip(*vertices, strict=True)]
    size = root(a * a + b * b)
    delta = root(max((a - x) ** 2 + (b - y) ** 2 for x, y in vertices))
    row = 2 * (a * m[:, 0] + b * m[:, 1]) + 3 * B * m[:, 2]
    matrix = np.stack((row * a, row * b), axis=2)
    # e g(e,M) - c g(c,m) = (e-c) g(e,M) +
    # c [(e-c)^T M_xy + c^T(M-m)_xy + 3/2 (M-m)_z].
    # Bound ||M_xy|| by the Frobenius norm of its entrywise majorant.
    norm = sqrt_up(((abs(m[:, :2]) + pad[:, :2]) ** 2).sum(axis=(1, 3)))
    noise = sqrt_up((pad[:, :2] ** 2).sum(axis=(1, 3)))
    z = sqrt_up((pad[:, 2] ** 2).sum(axis=2))
    remainder = (
        delta * r
        + up(size * (delta * norm + size * noise), B)
        + up(3 * size * z, 2)
        + loss * s
    )
    # Units are 2*B^2 for the center matrix and B for the scalar error.
    return matrix.reshape(15, 100), remainder


class Signed:
    def __init__(self):
        self.center = np.zeros((25, 100), object)
        self.error = np.zeros((25, 25), object)
        self.count = 0

    def include(self, ids, h, weights, m, pads, vertices, r, s, loss):
        matrix, remainder = linear_part(m, pads, vertices, r, s, loss)
        self.center[ids] += h.T @ weights @ matrix
        self.error[ids] += abs(h).T @ weights @ remainder
        self.count += 1

    def bound(self):
        magnitude = sqrt_up((self.center.reshape(25, 25, 4) ** 2).sum(axis=2))
        return self.error + up(magnitude, 2 * B)
