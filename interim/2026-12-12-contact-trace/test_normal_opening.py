"""Analytic checks for the clipped quartic trace and the two P8 ledgers."""

import json
import math
import unittest
from itertools import permutations
from pathlib import Path

import numpy as np
from normal_opening import ALPHA, ROUND_M, affine_positive, integrate, operators
from opening_history import HASHES, render, table

HERE = Path(__file__).resolve().parent


def polynomial(function):
    root, _ = operators()
    rows = []
    for j in (0, 1):
        x, y = (ALPHA @ np.array([[0.0, 0.0], [j, 1 - j], [1.0, 1.0]]) / 4).T
        rows.append(root @ function(x, y))
    return np.stack(rows)


class Quartic(unittest.TestCase):
    def test_affine_permutations(self):
        for corners, area, volume in (
            ((0, 0, 0), 0.0, 0.0),
            ((1, 0, 0), 1.0, 1 / 3),
            ((2, 1, 0), 1.0, 1.0),
            ((-1, -1, 1), 0.25, 1 / 12),
            ((-1, 0, 1), 0.5, 1 / 6),
            ((-1, 1, 1), 0.75, 5 / 12),
            ((-4, -3, 0), 0.0, 0.0),
        ):
            a, v = affine_positive(np.asarray(list(permutations(corners))))
            np.testing.assert_allclose(a, area, atol=1e-15, rtol=0)
            np.testing.assert_allclose(v, volume, atol=1e-15, rtol=0)

    def test_mixed_affine_gap_is_integrated_without_subdivision(self):
        a, b, v, w = integrate(polynomial(lambda x, y: x - 0.35), 0)
        self.assertTrue(a <= 0.65 <= b and b - a < 1e-12)
        self.assertTrue(v <= 0.65**2 / 2 <= w and w - v < 1e-12)

    def test_circle_hidden_from_corners(self):
        radius = 0.19
        f = polynomial(lambda x, y: radius**2 - (x - 0.5) ** 2 - (y - 0.5) ** 2)
        exact = math.pi * radius**2
        volume = exact * radius**2 / 2
        width = 1.0
        for depth in (3, 6, 9):
            a, b, v, w = integrate(f, depth)
            self.assertTrue(a <= exact <= b)
            self.assertTrue(v <= volume <= w)
            self.assertLess(b - a, width)
            width = b - a
        self.assertLess(width, 2e-5)

    def test_quartic_annulus(self):
        r, s = 0.18, 0.41

        def gap(x, y):
            t = (x - 0.5) ** 2 + (y - 0.5) ** 2
            return (t - r**2) * (s**2 - t)

        a, b, v, w = integrate(polynomial(gap))
        delta = s * s - r * r
        self.assertTrue(a <= math.pi * delta <= b)
        self.assertTrue(v <= math.pi * delta**3 / 6 <= w)

    def test_near_zero_is_unresolved(self):
        a, b, v, w = integrate(np.zeros((2, 15)))
        self.assertEqual((a, b, v), (0.0, 1.0, 0.0))
        self.assertAlmostEqual(w, ROUND_M)
        with self.assertRaises(ValueError):
            integrate(np.full((2, 15), np.nan))
        with self.assertRaises(ValueError):
            integrate(np.zeros((3, 15)))


class OpeningRecord(unittest.TestCase):
    def test_full_history_and_saved_comparisons(self):
        report, rows = render()
        self.assertEqual(report, json.loads((HERE / "opening.json").read_bytes()))
        self.assertEqual(table(rows).encode(), (HERE / "opening.csv").read_bytes())
        self.assertEqual(len(table(rows, all_steps=True).splitlines()), 8313)
        for side in HASHES:
            path = report[side]
            self.assertEqual(path["partial"], 182)
            self.assertEqual(path["partial_anchors"], 21)
            self.assertEqual(path["anchor_status_checks"], 32256)
            self.assertEqual(path["largest_missed_open"]["step"], 3547)
            self.assertEqual(path["largest_missed_contact"]["step"], 3607)
            self.assertLess(path["max_area_width_m2"], 2.2e-6)
            self.assertGreater(path["max_q6_area_abs_error_m2"][0], 0.10)


if __name__ == "__main__":
    unittest.main()
