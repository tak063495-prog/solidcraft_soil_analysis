"""Analytical controls for exact quartic compression and sign isolation."""

import math
import unittest
from fractions import Fraction

import numpy as np
from normal_rational import (
    CHILDREN,
    POWERS,
    basis,
    classify,
    error_atto,
    normal,
    split,
)

IX = np.array(
    [
        [0, 18, 17, 16, 15, 5, 21, 20, 19, 9, 23, 22, 12, 24, 14],
        [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14],
    ]
)
LOC = np.zeros((25, 2))
LOC[IX] = (
    np.array(POWERS)
    @ np.array([[[0, 0], [0, 1], [1, 1]], [[0, 0], [1, 0], [1, 1]]])
    / 4
)
X, Y = LOC.T
ZERO = np.zeros(25)


def bmat(points):
    return np.array(
        [
            [
                math.prod(int(v) ** power for v, power in zip(pt, a, strict=True))
                * 24
                // math.prod(math.factorial(i) for i in a)
                for a in POWERS
            ]
            for pt in points
        ],
        dtype=object,
    )


class NormalChecks(unittest.TestCase):
    def test_lagrange_and_mass(self):
        (root, d), (mass, q) = basis()
        np.testing.assert_array_equal(
            bmat(POWERS) @ root, np.eye(15, dtype=object) * 256 * d
        )
        np.testing.assert_array_equal(mass, mass.T)
        self.assertEqual(2 * mass.sum(), q)

    def test_subdivision_transports_all_quartics(self):
        for t, child in zip(split(), CHILDREN, strict=True):
            np.testing.assert_array_equal(
                bmat(POWERS) @ t, bmat(np.array(POWERS) @ child)
            )

    def test_degree_four_times_four(self):
        # The two triangles together are a unit square. x^4 y^4 integrates to 1/25.
        kind, _, (vector, den) = normal(ZERO, X**4, IX)
        self.assertEqual(kind, "compression")
        self.assertEqual(Fraction(sum(vector), den), Fraction(10**6, 5))
        self.assertEqual(
            Fraction(vector @ (256 * Y**4).astype(int).astype(object), 256 * den),
            Fraction(10**6, 25),
        )

    def test_subtract_before_rounding(self):
        small = np.full(25, 2.0**-93)
        _, _, (load, d) = normal(small, np.ones(25), IX)
        self.assertEqual(Fraction(sum(load), d), 10**6 * (1 - Fraction(1, 2**93)))

    def test_missing_negative_lobe_and_bounded_depth(self):
        same_corners = (X - 0.5) ** 2
        self.assertEqual(
            normal(ZERO, same_corners - 1 / 64, IX, depth=0), ("undecided", 0, None)
        )
        self.assertEqual(normal(ZERO, same_corners - 1 / 64, IX), ("partial", 1, None))
        self.assertEqual(
            normal(ZERO, same_corners + 1 / 64, IX)[:2], ("compression", 1)
        )
        self.assertEqual(normal(same_corners + 1 / 64, ZERO, IX)[:2], ("open", 1))
        self.assertEqual(normal(ZERO, ZERO, IX)[:2], ("zero", 0))

    def test_two_sided_norm_ceiling(self):
        z = np.zeros(25, dtype=object)
        self.assertEqual(error_atto((z, 1), ZERO), 0)
        z[:2] = 1
        self.assertEqual(error_atto((z, 1), ZERO), 2 * 10**18)
        z[1] = 0
        self.assertEqual(error_atto((z, 1), ZERO), math.isqrt(2 * 10**36) + 1)

    def test_invalid_inputs(self):
        for a in (np.full(25, np.inf), np.zeros(24)):
            with self.assertRaises(ValueError):
                normal(a, ZERO, IX)
        with self.assertRaises(ValueError):
            normal(ZERO, ZERO, np.zeros_like(IX))
        with self.assertRaises(ValueError):
            classify(np.zeros((2, 15)), 0)
