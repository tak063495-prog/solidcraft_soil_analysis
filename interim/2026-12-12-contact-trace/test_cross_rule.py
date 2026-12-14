"""Check residual directions, signed attribution and the archived P8 replay."""

import unittest

import numpy as np
from cross_rule import (
    COUNT,
    HERE,
    NAMES,
    PROBES,
    TOL,
    digest,
    load,
    residual,
    separation,
    summarize,
)


class CrossRuleTests(unittest.TestCase):
    def test_signed_cancellation(self):
        a = np.array([[2.0, 0], [1.0, 1]])
        b = np.array([[1.0, 0], [1.0, 1]])
        c = np.array([[3.0, 0], [0.0, 1]])
        rows = separation(a, c, b)
        np.testing.assert_array_equal(rows, [[1, 4, 1, -1, 2], [1, 1, 0, 0, 0]])
        summary = summarize(rows, b)
        self.assertEqual(summary["displacement_share"], -1)
        self.assertEqual(summary["quadrature_share"], 2)
        self.assertIsNone(summarize(rows[1:], b[1:])["quadrature_share"])
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            separation(a, c, b * np.nan)

    def test_residual_components(self):
        before = np.zeros((1, 2, 1, 3))
        load = np.array([[[3.0, 4.0, 12.0]]])
        result = residual(load, before, np.array([1.0]), np.array([2.0]))
        np.testing.assert_allclose(result[0] ** 2, [339 / 4, 50 / 4, 288 / 4, 1 / 4])
        before[:, 0] = -load
        before[:, 1] = load
        np.testing.assert_array_equal(
            residual(load, before, np.array([0.0]), np.array([1.0])), 0
        )

    def test_all_saved_stages(self):
        prior = load(HERE / "probe-history.json")
        saved = load(HERE / "cross-rule.json")
        self.assertEqual(saved["source"], digest(HERE / "probe-history.json"))
        self.assertEqual(saved["source"], PROBES)
        self.assertEqual(saved["tolerance"], TOL)
        for side, data in saved["sides"].items():
            full = data["windows"]["all"]
            self.assertEqual(data["first_cross_sliding"], 830)
            self.assertEqual(full["steps"], COUNT)
            self.assertGreater(
                data["early"]["830"]["integral"]["quadrature_share"], 0.98
            )
            self.assertEqual(full["residual"]["outside"]["over"], 0)
            self.assertEqual(full["residual"]["tangential"]["increment"], 3439)
            parts = [data["windows"][stage] for stage in NAMES]
            for name, result in full["residual"].items():
                self.assertEqual(
                    sum(r["residual"][name]["over"] for r in parts), result["over"]
                )
                self.assertEqual(
                    max(r["residual"][name]["max"] for r in parts), result["max"]
                )
            for window in ("observed", "all"):
                score = data["windows"][window]["integral"]
                self.assertAlmostEqual(
                    score["displacement_share"] + score["quadrature_share"], 1
                )
                self.assertAlmostEqual(
                    score["relative"],
                    prior["sides"][side]["integral"][window]["relative"],
                )
            for key in ("displacement_m3", "quadrature_m3", "total_m3"):
                self.assertAlmostEqual(
                    np.linalg.norm([r["integral"][key] for r in parts]),
                    full["integral"][key],
                    places=15,
                )
