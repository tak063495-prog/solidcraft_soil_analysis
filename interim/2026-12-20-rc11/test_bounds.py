"""Exercise directed contact bounds, including cancellation and mixed active sets."""

import math
import unittest
from fractions import Fraction
from unittest.mock import patch

import numpy as np
from blocks import B, include, sr
from dual import SCALE, majorant, norms, orient

# isort: split
from paired_inverse import enclosure


class TestBound(unittest.TestCase):
    def test_opposing_axes(self):
        # Two unit disks have orthogonal images. Triangle inequality
        # gives 2, whereas the sum is in a square of radius sqrt(2).
        matrix = np.array([[100, 0, 0, 0], [0, 0, 100, 0], [0] * 4, [0] * 4], object)
        for square, expected in [(Fraction(0), 142), (Fraction(1), 242)]:
            ans = majorant(matrix, norms(matrix), np.array([1, 1], object), square)
            self.assertEqual(ans.tolist(), [expected, 0])

    def test_support(self):
        rng = np.random.default_rng(881)
        for _ in range(8):
            m = rng.integers(-1000, 1000, (6, 6)).astype(object)
            radii = np.array([2, 0, 3], object)
            square = Fraction(7, 3)
            upper = majorant(m, norms(m), radii, square)
            for i in range(3):
                for angle in np.linspace(0, math.pi, 91):
                    y = np.array([math.cos(angle), math.sin(angle)]) @ m[
                        2 * i : 2 * i + 2
                    ].astype(float)
                    exact = np.linalg.norm(y.reshape(3, 2), axis=1) @ radii + math.sqrt(
                        square
                    ) * np.linalg.norm(y)
                    self.assertLessEqual(exact, upper[i] + 1e-9)

    def test_component_order(self):
        m = np.arange(16).reshape(4, 4)
        self.assertTrue(np.array_equal(orient(orient(m)), m))
        self.assertEqual(orient(m)[2, 1], m[3, 0])

    def test_signed_contraction(self):
        one = np.array([7], object)
        m = np.array([[0, SCALE], [-SCALE, 0]], object)
        rate, box = enclosure(m, np.array([[0]], object), one)
        self.assertLess(rate, 10**9)
        self.assertGreaterEqual(box[0] ** 2 * 2, 49)
        with self.assertRaises(ValueError):
            enclosure(m, np.array([[2 * SCALE]], object), one)

    def test_contact_switch(self):
        ids = np.arange(15)
        center = np.full((15, 100), 2 * B**2, object)
        trans = np.full((15, 100), B**2, object)
        one = np.ones((15, 25), dtype=int).astype(object)
        zero = one * 0
        for certain in (False, True):
            now = sr.Signed()
            with patch.object(sr, "definite", return_value=certain):
                include(
                    now,
                    ids,
                    [1, 2, 3],
                    None,
                    1,
                    [B, B // 2],
                    center,
                    trans,
                    one,
                    one,
                    zero,
                    zero,
                    [3 * B // 4],
                )
            lo = 0 if not certain else B // 4
            for active, loss in [(int(certain), lo), (1, B // 2)]:
                truth = 2 * B * (active * B + loss)
                self.assertLessEqual(
                    abs(truth - now.center[0, 0]), 2 * B * now.error[0, 0]
                )
            self.assertEqual(now.error[0, 0], (B // 8 if certain else 3 * B // 4) + 1)


if __name__ == "__main__":
    unittest.main()
