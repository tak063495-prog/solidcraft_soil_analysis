import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare import compare, difference, require_grid
from guide import ramp
from refine import grid


class Nested(unittest.TestCase):
    def test_subdivision_retains_exact_knots(self):
        knots = np.array([1.0, 1.0015625, 1.025, 1.3])
        points = np.array([v for _, v in grid(knots, 8)])
        np.testing.assert_array_equal(points[7::8], knots[1:])
        self.assertTrue((np.diff(points) > 0).all())
        require_grid(knots, np.r_[1.0, points], 8)
        require_grid(knots, np.r_[1.0, points[:14]], 8)

    def test_reject_skipped_knot_and_reverse(self):
        knots = np.array([1.0, 1.125, 1.25])
        for row in (
            [1.0, 1.0625, 1.11, 1.125, 1.165, 1.20, 1.25],
            [1.0, 1.0625, 1.0625, 1.125],
            [1.0, 1.0625, 1.125, 1.01],
        ):
            with self.assertRaises((AssertionError, ValueError)):
                require_grid(knots, np.array(row), 2)

    def test_stopped_path_never_claims_target(self):
        a = np.ones((661, 2))
        paths = [
            {"name": "original", "samples": {1.125: a, 1.25: a}},
            {"name": "half", "samples": {1.125: 2 * a, 1.2: a}},
        ]
        pair = compare([1.0, 1.125, 1.25], paths)[0]
        self.assertEqual(pair["paths"], ["original", "half"])
        self.assertEqual([r["F"] for r in pair["rows"]], [1.125])
        self.assertAlmostEqual(pair["rows"][0]["relative"], 0.5)

    def test_relative_norm_and_peak_vector(self):
        a = np.ones((661, 2))
        b = a.copy()
        b[410] += [3.0, 4.0]
        d = difference(b, a)
        self.assertAlmostEqual(d["relative"], 5 / np.sqrt(1322.0))
        self.assertEqual(d["max_mm"], 5000.0)
        self.assertEqual(d["peak_point"], 410)
        for v in (np.zeros_like(a), a[:660], np.full_like(a, np.nan)):
            with self.assertRaises((AssertionError, ValueError)):
                difference(a, v)

    def test_external_guide_is_piecewise_linear(self):
        q = np.array([0.25, 0.75, 1.0])
        u = np.array([[0.5], [1.0], [1.5]])
        for p, f in [
            (0.0, 0.0),
            (0.125, 0.25),
            (0.5, 0.75),
            (0.75, 1.0),
            (1.0, 1.5),
            (1.125, 1.75),
        ]:
            np.testing.assert_array_equal(ramp(q, u, p), [f])
