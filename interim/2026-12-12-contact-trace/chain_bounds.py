"""Rigorous componentwise error transport for compressed single-update steps."""

import math
from fractions import Fraction

import numpy as np
from face_equilibrium import INVERSE, integers, product
from first_slip import ATTO
from normal_rational import basis, split
from slip_contraction import BOX, ROUND, WEIGHT_DEPTH
from slip_transfer import ceil_root

K = 200000
ROOT = np.frompyfunc(math.isqrt, 1, 1)


def up(n, d):
    return (n + d - 1) // d


class Support:
    """Union from the first possible slip, including cells that may re-stick."""

    def __init__(self, ix, *, reuse=True):
        self.ix = ix
        # Internal nodes whose every leaf is already in the union.
        self._full = set() if reuse else None
        self.weights = np.zeros((25, 25), object)
        self.cells = set()
        self.den = 2 * 4**WEIGHT_DEPTH * (basis()[0][1] * 16**WEIGHT_DEPTH) ** 2

    def include(self, p, d):
        root, m = basis()[0]

        def visit(t, h, face, index, level):
            x, y, z = t.T * (m * BOX.denominator)
            err = abs(h).sum(axis=1) * (2 * d * BOX.numerator)
            if min(z - err) <= 0:
                raise ValueError("compression not guaranteed")
            # Never skip compression. Nonnegative subdivision makes this
            # parent inequality sufficient for every descendant as well.
            node = face, level, index
            if self._full is not None and node in self._full:
                return True
            if np.all(
                9 * (z - err) ** 2 >= 4 * ((abs(x) + err) ** 2 + (abs(y) + err) ** 2)
            ):
                return (face, index) in self.cells if level == WEIGHT_DEPTH else False
            if level == WEIGHT_DEPTH:
                key = face, index
                if key not in self.cells:
                    self.cells.add(key)
                    high = abs(h).max(axis=0)
                    nodes = self.ix[face]
                    self.weights[np.ix_(nodes, nodes)] += np.outer(high, high)
                return True
            full = True
            for j, op in enumerate(split()):
                # Visit every sibling, even after finding a partially covered one.
                if not visit(op @ t, op @ h, face, index * 4 + j, level + 1):
                    full = False
            if full and self._full is not None:
                self._full.add(node)
            return full

        for j, t in enumerate(p):
            visit(t.T, root, j, 0, 0)

    def initial(self, prior):
        w = self.weights.sum(axis=1)
        if (
            w.tolist() != prior["weights"]
            or self.den != prior["denominator"]
            or len(self.cells) != prior["old_cells"]
        ):
            raise ValueError("inconsistent history support")
        return up(6 * prior["old_error_1e-18_m"] * K * w, self.den)

    def force(self, e, free, ids, other):
        # e is an upper bound per displacement component, in attometres.
        # This bounds the integral of |N_i| times the NORM of the slip
        # error, before cancellation, so later steps can use nonexpansivity.
        if e.shape != (600,) or e.dtype != object or min(e) < 0:
            raise ValueError("invalid box")
        full = np.zeros(750, object)
        full[free] = e
        a = full.reshape(250, 3)
        x, y, z = (a[ids] + a[other]).T
        t2 = x * x + y * y
        r = ROOT(t2)
        length = r + (r * r < t2).astype(object) + up(3 * z, 2)
        return up(K * (self.weights @ length), self.den)


class Response:
    def __init__(self, verified, x):
        self.verified = verified
        squared = (x * x).sum(axis=2)
        self.pairs = ROOT(squared) + 1
        self.row = ROOT(squared.sum(axis=1) // 2) + 1

    def apply(self, forces):
        return up(self.pairs @ forces, ROUND)

    def step(self, residual):
        values, unit, _, _ = residual
        return np.linalg.solve(self.verified[2], np.asarray(values, float) / unit)

    def signed_defect(self, residual):
        a, d, _ = self.verified
        values, unit, radius, _ = residual
        guess, h = integers(self.step(residual))
        diff = product(a, guess[:, None])[:, 0] * unit - values * (d * h)
        solve = math.ceil(ATTO * INVERSE * Fraction(max(abs(diff)), d * h * unit))
        loads = up(self.row * (radius.numerator * ATTO), ROUND * radius.denominator)
        return up(abs(guess) * ATTO, h) + solve, loads, (guess, h, solve)

    def defect_parts(self, residual):
        return self.signed_defect(residual)[:2]

    def defect(self, residual):
        center, loads = self.defect_parts(residual)
        return center + loads


def history_ratio(force, scale):
    if force.shape != (25,) or force.dtype != object or min(force) < 0 or scale < 1:
        raise ValueError("invalid history")
    return ceil_root(2 * (force @ force) / scale)


def invariant(base, response, bound):
    """Find a strict invariant box. Certify contraction in its weighted norm."""
    if base.shape != (600,) or base.dtype != object or min(base) < 0:
        raise ValueError("invalid defects")
    e = base + 1
    for count in range(1, 201):
        if max(e) >= BOX * ATTO:
            break
        forces = bound(e)
        shift = response.apply(forces)
        target = base + 1 + shift
        if np.all(target <= e):
            factor = max(up(shift * 10**9, e))
            if not 0 <= factor < 10**9:
                break
            return e, forces, factor, count
        e = target
    raise ValueError("no invariant box certified")
