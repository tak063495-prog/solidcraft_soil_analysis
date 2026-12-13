import json
import unittest
from unittest.mock import patch

import numpy as np
from spatial import (
    HERE,
    ORDERS,
    comparison,
    digest,
    integrate,
    patches,
    quadrature,
    summarize,
)


class SpatialIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mesh = patches()

    def test_reference_triangle_and_barycentrics(self):
        for q in (*ORDERS, 4):
            w, coords, basis = quadrature(q)
            self.assertEqual(len(w), q * q)
            np.testing.assert_allclose(w @ coords, 1 / 3, atol=2e-15, rtol=0)
            np.testing.assert_allclose(w @ basis, 1 / 15, atol=2e-15, rtol=0)

    def test_all_rules_recover_constant_sliding_and_exact_skip(self):
        jumps = np.tile(np.array([3e-5, 4e-5, -2e-5]), (1, 2, 15, 1))
        jumps[:, 1, :, :2] = 0
        values, counts, skip = integrate(*self.mesh, jumps, np.zeros(1))
        for name, val in values.items():
            np.testing.assert_allclose(val[:2], [6e-6, 8e-6], atol=1e-18, rtol=0)
            adaptive = name.startswith("D")
            self.assertEqual(skip[name], 0.5 if adaptive else 0)
            self.assertEqual(counts[name], 16 if adaptive else 2 * int(name[1:]) ** 2)

    @patch("spatial.DEPTHS", (1, 2))
    def test_unloading_cannot_erase_already_slipped_area(self):
        jumps = np.tile(np.array([2e-5, 0.0, -1e-5]), (2, 2, 15, 1))
        jumps[1, :, :, 0] = 1e-5
        values, _, skip = integrate(*self.mesh, jumps, np.zeros(2))
        for name, val in values.items():
            self.assertEqual(skip[name], 0)
            np.testing.assert_allclose(val[:2], [5e-6, 0], atol=1e-18, rtol=0)

    def test_nonpositive_compression_margin_is_rejected(self):
        with self.assertRaises(AssertionError):
            integrate(*self.mesh, np.zeros((1, 2, 15, 3)), np.zeros(1))

    def test_unknown_denominator_is_not_zero_error(self):
        ref = {"center_m3": [0.0, 0.0], "radius_m3": 0.01}
        data = comparison(ref, np.zeros(3), 0, 1.0)
        self.assertIsNone(data["frozen_max"])
        self.assertIsNone(data["path_max"])

    def test_saved_cases_and_point_counts(self):
        report = json.loads((HERE / "spatial.json").read_bytes())
        for name, value in report["sources_sha256"].items():
            self.assertEqual(digest(HERE / name), value)
        rows = report["rows"]
        self.assertEqual(report["summary"], summarize(rows))
        self.assertEqual(
            [(r["case"], r["step"]) for r in rows],
            [("minus", n) for n in range(829, 851)]
            + [("plus-860", n) for n in range(830, 861)],
        )
        for row in rows:
            for key, rule in row["rules"].items():
                if key.startswith("D"):
                    self.assertEqual(rule["points"] % 16, 0)
                    self.assertLessEqual(rule["points"], 32 * 4 ** int(key[1:]))
                if row["step"] >= 830:
                    self.assertLessEqual(rule["frozen_min"], rule["frozen_max"])
                    self.assertLessEqual(rule["frozen_max"], rule["path_max"])
        self.assertFalse(report["passed"])
        self.assertIsNone(report["full_history_relative_upper"])
