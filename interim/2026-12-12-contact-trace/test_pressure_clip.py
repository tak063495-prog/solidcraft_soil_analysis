"""Analytic quartics, clipping permutations and the archived partial contact records."""

import json
import math
import unittest
from itertools import permutations
from pathlib import Path

import numpy as np
from pressure_band import render, table
from pressure_clip import ALPHA, clipped_bounds, clipped_moments
from test_normal_opening import polynomial


class ClippedQuarticTests(unittest.TestCase):
    def test_every_basis_function_is_recovered_across_the_cut(self):
        expected = (ALPHA + 1) / 105
        for values in (
            (1, 2, -3),
            (0, -1, 3),
            (0, 0, -1),
            (1e-8, -1, -2),
            (4, -1e-9, 3),
        ):
            for p in permutations(values):
                plane = np.tile(p, (15, 1))
                block = np.eye(15)
                a = clipped_moments(block, plane)
                b = clipped_moments(block, -plane)
                self.assertGreaterEqual(a.min(), 0.0)
                self.assertGreaterEqual(b.min(), 0.0)
                np.testing.assert_allclose(a + b, expected, atol=2e-16, rtol=1e-14)

    def test_single_corner_monomial(self):
        # Clip at lambda0 = c. The normalized integral of lambda0^4 is
        # 2 times the integral of t^4(1-t) from c to 1.
        c = 0.37
        row = np.flatnonzero(ALPHA[:, 0] == 4).item()
        for exponent in (4, 5):
            goal = 2 * (
                (1 - c ** (exponent + 1)) / (exponent + 1)
                - (1 - c ** (exponent + 2)) / (exponent + 2)
            )
            w = clipped_moments(np.eye(15)[row : row + 1], np.array([[1 - c, -c, -c]]))
            self.assertAlmostEqual(
                w.sum() if exponent == 4 else w[0, 0], goal, places=15
            )

    def test_quartic_contacts_and_vanishing_force(self):
        for c in (0.09, 0.45, 0.83):
            patch = polynomial(lambda x, y, cut=c: x**4 - cut**4)
            exact = (1 - c**5) / 5 - c**4 * (1 - c)
            centroid = np.array([((1 - c**6) / 6 - c**4 * (1 - c**2) / 2) / exact, 0.5])
            for depth in (1, 4, 8):
                bounds, box = clipped_bounds(patch, depth)
                self.assertTrue(bounds[0] <= exact <= bounds[1])
                if box is not None:
                    self.assertTrue(
                        np.all((box[:, 0] <= centroid) & (centroid <= box[:, 1]))
                    )
            self.assertLess(bounds[1] - bounds[0], 1e-7)
        for v in (0.0, -1.0):
            bounds, box = clipped_bounds(np.full((2, 15), v), 3)
            self.assertIsNone(box)
            self.assertEqual(bounds[0], 0.0)

    def test_interior_disk_hidden_from_corners(self):
        r = 0.19
        xy = np.array([0.4, 0.6])
        patch = polynomial(lambda x, y: r * r - (x - xy[0]) ** 2 - (y - xy[1]) ** 2)
        goal = math.pi * r**4 / 2
        width = 1.0
        for depth in (4, 7, 9):
            bounds, box = clipped_bounds(patch, depth)
            self.assertTrue(bounds[0] <= goal <= bounds[1])
            self.assertTrue(np.all((box[:, 0] <= xy) & (xy <= box[:, 1])))
            self.assertLess(bounds[1] - bounds[0], width)
            width = bounds[1] - bounds[0]

    def test_both_archived_series(self):
        folder = Path(__file__).parent
        result, rows = render()
        self.assertEqual(
            result, json.loads((folder / "pressure-band.json").read_bytes())
        )
        self.assertEqual(
            table(rows, all_steps=True).encode(),
            (folder / "pressure-band.csv").read_bytes(),
        )
        for side in ("plus", "minus"):
            s = result[side]
            self.assertEqual((s["partial"], s["q6_comparable"]), (182, 160))
            self.assertEqual(s["smaller"]["clipped_width_kn"], 182)
            self.assertEqual(s["smaller"]["depth10_diagonal_m"], 182)
            self.assertLess(s["maximum"]["depth10_diagonal_m"]["value"], 1.14e-8)
