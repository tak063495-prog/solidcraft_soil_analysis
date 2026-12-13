"""Analytic first moments, support loss, and pressure-center replay checks."""

import csv
import json
import math
import unittest
from pathlib import Path

import numpy as np
from normal_opening import integrate
from opening_history import table
from pressure_center import center, distance, render
from test_normal_opening import polynomial

HERE = Path(__file__).resolve().parent


class PressureCenter(unittest.TestCase):
    def inside(self, bounds, volume, x, y):
        for (a, b), exact in zip(
            bounds[2:].reshape(-1, 2), [volume, x * volume, y * volume], strict=True
        ):
            self.assertTrue(a <= exact <= b, (a, b, exact))
        rect = center(bounds)
        self.assertEqual(distance(rect, np.array([x, y]))[0], 0.0)

    def test_quartic_without_clipping(self):
        v = 1 + 1 / 8
        values = polynomial(lambda x, y: 1 + x**3 * y)
        bounds = integrate(values, depth=0, moments=True)
        self.inside(bounds, v, (0.5 + 0.1) / v, (0.5 + 1 / 12) / v)

    def test_affine_partial_contact_and_reflection(self):
        for flip in [False, True]:
            t = 0.35
            f = polynomial(lambda x, y, flip=flip, t=t: (y if flip else x) - t)
            c = (2 + t) / 3
            target = (0.5, c) if flip else (c, 0.5)
            previous = 2.0
            for depth in (0, 4, 8):
                bounds = integrate(f, depth, moments=True)
                np.testing.assert_array_equal(integrate(f, depth), bounds[:4])
                self.inside(bounds, (1 - t) ** 2 / 2, *target)
                rect = center(bounds)
                width = np.linalg.norm(rect[:, 1] - rect[:, 0])
                self.assertLess(width, previous)
                previous = width
            self.assertLess(previous, 1e-6)

    def test_small_interior_patch(self):
        x, y, r = 0.31, 0.68, 0.127
        field = polynomial(lambda a, b: r * r - (a - x) ** 2 - (b - y) ** 2)
        bounds = integrate(field, moments=True)
        self.inside(bounds, math.pi * r**4 / 2, x, y)
        self.assertLess(distance(center(bounds), np.array([x, y]))[1], 1e-6)

    def test_no_force_and_undefined_center(self):
        for value in (0.0, -1.0):
            self.assertIsNone(center(integrate(np.full((2, 15), value), moments=True)))
        with self.assertRaises(ValueError):
            center(np.array([0, 1, -1, 1, 0, 0, 0, 0]))
        self.assertEqual(distance(np.array([[1, 4], [1, 5]]), np.array([7, 9]))[0], 5)

    def test_saved_history(self):
        data, rows = render()
        self.assertEqual(data, json.loads((HERE / "pressure-center.json").read_bytes()))
        self.assertEqual(
            table(rows, all_steps=True).encode(),
            (HERE / "pressure-center.csv").read_bytes(),
        )
        with (HERE / "opening.csv").open(encoding="ascii", newline="") as f:
            for old, new in zip(csv.DictReader(f), rows, strict=True):
                for key in (
                    "side",
                    "step",
                    "stage",
                    "progress",
                    "anchor",
                    "contact_min_kn",
                    "contact_max_kn",
                ):
                    self.assertEqual(old[key], str(new[key]))
                self.assertAlmostEqual(
                    float(old["q6_contact_kn"]), new["q6_contact_kn"], places=11
                )
                self.assertEqual(new["q6_x_m"] is None, int(old["probes"]) == 72)
        for side in ("plus", "minus"):
            info = data[side]
            self.assertEqual(info["partial"], 182)
            self.assertEqual(info["comparable"], 160)
            self.assertEqual(len(info["q6_no_contact_steps"]), 22)
            self.assertEqual(info["largest_distance"]["lower_step"], 3718)
            self.assertEqual(info["largest_anchor_distance"]["upper_step"], 1048)


if __name__ == "__main__":
    unittest.main()
