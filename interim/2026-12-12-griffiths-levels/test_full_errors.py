"""Verify held-only comparisons and the common and depth-dependent error terms."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from audit_level import HERE, comparison
from full_errors import FULL, PAGE, build, errors, extend, independent, render, summary
from secant_path import read


class ErrorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        final = FULL.exists() and read(FULL)["full"]["source"]["generation"] == "final"
        cls.data = build(final)

    def test_original_targets_and_diagnostic_are_separate(self):
        self.assertEqual(PAGE.read_bytes(), render(self.data))
        base, mirror = (self.data["cases"][k] for k in ("one", "reflected"))
        self.assertFalse(base["metrics"]["depth_variation_passed"])
        self.assertTrue(mirror["metrics"]["depth_variation_passed"])
        self.assertEqual(base["metrics"]["displacement_sample_relative_L2_limit"], 0.05)
        self.assertEqual(mirror["planes_mm"][0], mirror["planes_mm"][2])
        self.assertNotEqual(base["planes_mm"][0], base["planes_mm"][2])
        delta = np.subtract(mirror["max_error_um"], base["max_error_um"])
        gap = np.subtract(mirror["gap_um"], base["gap_um"])
        self.assertEqual(
            (delta.argmax() + 1, delta.argmin() + 1, gap.argmin() + 1), (325, 451, 102)
        )
        self.assertEqual(np.count_nonzero((gap < 0) & (delta > 0)), 298)
        self.assertEqual(np.count_nonzero((gap < 0) & (delta < 0)), 207)
        self.assertAlmostEqual(delta[324], 632.49630009)
        self.assertAlmostEqual(gap[101], -100.88855440)

    def test_increase_ranking_excludes_negative_and_zero_contributions(self):
        base = self.data["cases"]["one"]
        diff = summary(base, self.data["cases"]["reflected"])
        self.assertEqual(diff["gap_decreased"], 505)
        self.assertEqual(diff["top_mse_increase_ids"][:3], [325, 322, 388])
        self.assertAlmostEqual(diff["share_of_positive_increases"], 0.4072064656)
        self.assertAlmostEqual(diff["rms_um"]["scatter_um2"][1], 3.1566705684)
        flat = summary(base, base)
        self.assertEqual(flat["top_mse_increase_ids"], [])
        self.assertIsNone(flat["share_of_positive_increases"])

    def test_decomposition_and_nonadjacent_depth_pair(self):
        ref = np.ones((661, 2)) * 1e-3
        u = np.stack([ref] * 3)
        u[:, 0, 0] += 3e-6
        u[:, 0, 1] += [-4e-6, 0, 4e-6]
        metrics = comparison.displacement_metrics(
            ref, dict(zip(comparison.DEPTHS, u, strict=True))
        )
        d = errors(ref, u, metrics)
        for key, v in [
            ("max_error_um", 5),
            ("gap_um", 8),
            ("mean_error_sq_um2", 9),
            ("scatter_um2", 32 / 3),
            ("mse_um2", 9 + 32 / 3),
        ]:
            self.assertAlmostEqual(d[key][0], v)
            self.assertEqual(max(d[key][1:]), 0)
        with self.assertRaisesRegex(ValueError, "three planes"):
            errors(ref, u[:2], metrics)
        with self.assertRaisesRegex(ValueError, "different scores"):
            errors(ref, u, dict(metrics, depth_variation_passed=False))

    def test_intermediate_and_stopped_results_cannot_be_scored(self):
        with (
            patch("full_errors.FULL", HERE / "fine-full-7.json"),
            self.assertRaisesRegex(ValueError, "terminal"),
        ):
            independent(None, None, None, None, None)
        d = read(HERE / "fine-full-7.json")
        d["full"]["source"]["generation"] = "stopped"
        with (
            patch("full_errors.read", return_value=d),
            self.assertRaisesRegex(ValueError, "missing hold"),
        ):
            independent(None, None, None, None, None)

    def test_extend_refuses_incomplete_or_modified_base(self):
        cases = {k: self.data["cases"][k] for k in ("one", "reflected")}
        base = {**self.data, "cases": cases}
        with tempfile.TemporaryDirectory() as tmp:
            page = Path(tmp) / "working.html"
            page.write_bytes(render(base))
            with self.assertRaisesRegex(ValueError, "full result"):
                extend(page, base)
            fixture = {**base, "cases": {**cases, "full": {"fixture": True}}}
            old = page.read_bytes() + b" "
            page.write_bytes(old)
            with self.assertRaisesRegex(ValueError, "different report"):
                extend(page, fixture)
            self.assertEqual(page.read_bytes(), old)
            page.write_bytes(render(base))
            extend(page, fixture)
            self.assertEqual(page.read_bytes(), render(fixture))
