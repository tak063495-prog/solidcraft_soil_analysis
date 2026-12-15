"""A common incident vector drives both tangential and normal displacements."""

import math
import unittest
from itertools import product
from types import SimpleNamespace

import numpy as np
from coupled_gain import coupled, leading_twice, root
from jump_bounds import gain
from patch_moments import operator


def block(*rows):
    return np.array(rows, object)


class CoupledGain(unittest.TestCase):
    def test_upward_rational_root(self):
        for k in [0, 1, 123, 10**85 + 23]:
            for d in (1, 7, 2**62):
                for n in (k * k * d, k * k * d + 1, (k + 1) ** 2 * d - 1):
                    x = root(n, d)
                    self.assertGreaterEqual(x * x * d, n)
                    if x:
                        self.assertLess((x - 1) ** 2 * d, n)
        for x, y in [(-1, 1), (2, 0), (0, False), (3.5, 2)]:
            with self.assertRaises(ValueError):
                root(x, y)
        self.assertEqual(leading_twice(5, 4, 5), 18)
        self.assertEqual(leading_twice(9, -12, 16), 50)

    def test_orthogonal_directions(self):
        # sup 4|x|+3|y| on x^2+y^2=1 is exactly 5.
        e = np.zeros((3, 2), object)
        for n in (100, 10**30):
            m = block([4 * n, 0], [0, 0], [0, 2 * n])
            value = coupled(m, e)
            self.assertGreaterEqual(value, 5 * n)
            self.assertLess(value, 54 * n // 10)
            self.assertLess(value, gain(m, e))
            for signed in (m[:, ::-1], -m, m * block([1, -1], [-1, 1], [1, -1])):
                self.assertEqual(coupled(signed, e), value)

    def test_aligned_and_zero_blocks(self):
        e = np.zeros((3, 2), object)
        m = block([30, 0], [40, 0], [-20, 0])
        self.assertEqual(coupled(m, e), 80)
        for where in (slice(2), slice(2, 3), slice(3)):
            x = m.copy()
            x[where] = 0
            self.assertEqual(coupled(x, e), gain(x, e))

    def test_all_error_signs_for_integer_directions(self):
        # Prove the desired inequality by squaring twice with integer arithmetic:
        # 2*gain*|w| - 3*|Z w| >= 2*|T w|.
        e = block([3, 2], [2, 1], [2, 4])
        for m in (
            block([0, 37], [-400, -24], [27, 127]),
            block([90, 6], [-17, 95], [31, -4]),
        ):
            bound = coupled(m, e)
            self.assertLessEqual(bound, gain(m, e))
            for signs in product((-1, 1), repeat=6):
                x = m + np.array(signs, object).reshape(3, 2) * e
                for a, b in product(range(-3, 4), repeat=2):
                    p, q, r = x @ np.array([a, b], object)
                    budget = 4 * bound**2 * (a * a + b * b)
                    t = 4 * (p * p + q * q)
                    z = 9 * r * r
                    self.assertGreaterEqual(budget - t - z, 0)
                    self.assertGreaterEqual((budget - t - z) ** 2, 4 * t * z)

    def test_occupied_support(self):
        rng = np.random.default_rng(851)
        support = SimpleNamespace(
            ix=np.array([range(15), range(10, 25)]),
            cells={(0, 0), (1, 139), (1, 140), (0, 65535)},
        )
        response = rng.integers(-(10**6), 10**6, size=(25, 3, 25, 2)).astype(object)
        error = rng.integers(0, 13, size=(3, 25, 2)).astype(object)
        m, d = operator(support, (response, error))
        n, e = operator(support, (response, error), metric=coupled)
        self.assertEqual(d, e)
        self.assertTrue(np.all(n >= 0) and np.all(n <= m) and np.any(n < m))
        self.assertTrue(math.isfinite(float(e)))

    def test_invalid_response(self):
        a = np.ones((3, 2), object)
        for x, e in (
            (a[:2], a),
            (a, a[:2]),
            (a, -a),
            (a.astype(float), a),
            (a, a.astype(float)),
        ):
            with self.assertRaises(ValueError):
                coupled(x, e)
