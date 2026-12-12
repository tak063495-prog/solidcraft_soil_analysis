"""Check the retained wet-column order sweep and byte-for-byte controls."""

import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_wet_joint_quadrature as study
import run_wet_joint_quadrature as driver


def read(path):
    return json.loads(path.read_bytes())


class Orders(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base, cls.clock, cls.original = study.references()
        cls.first = driver.refined_references(cls.base)
        cls.second = driver.refined_references(cls.base, second=True)
        cls.binary = read(HERE.parent / "2026-12-12-mc-tangent/after.json")[
            "solver_sha256"
        ]

    def check_value(self, actual, saved):
        if isinstance(actual, dict):
            self.assertEqual(actual.keys(), saved.keys())
            for k, v in actual.items():
                self.check_value(v, saved[k])
        elif isinstance(actual, (list, float)):
            np.testing.assert_allclose(actual, saved, rtol=1e-11, atol=1e-27)
        else:
            self.assertEqual(actual, saved)

    def test_same_orders_on_two_builds(self):
        for q in (10, 16):
            name = f"q{q}"
            old = read(driver.STUDY / name / "cost.json")
            new = read(HERE / name / "cost.json")
            self.assertNotEqual(old.pop("solver_sha256"), new.pop("solver_sha256"))
            for cost in old, new:
                self.assertGreater(cost.pop("seconds"), 0)
            self.assertEqual(old, new)
            self.assertEqual(
                read(HERE / name / "material.json"),
                read(driver.STUDY / name / "material.json"),
            )

    def test_every_original_and_refined_comparison(self):
        for q in range(10, 17):
            with self.subTest(order=q):
                d = HERE / f"q{q}"
                meta, fields = study.read_level(HERE, q, self.clock, self.base)
                study.check_material(read(d / "material.json"), meta)
                summary = read(d / "summary.json")
                self.assertEqual(summary["order"], q)
                self.assertEqual(summary["threshold"], 0.001)
                self.assertEqual(summary["reference_sha256"], study.SHIFT_SHA)
                self.assertEqual(
                    summary["refined_reference_sha256"], driver.REFINED_SHA
                )
                self.assertEqual(summary["solver_sha256"], self.binary)
                for field in (
                    "active_points",
                    "anchors",
                    "accepted",
                    "solver_sha256",
                    "steps_sha256",
                    "principal_sha256",
                    "increments_sha256",
                ):
                    self.assertEqual(meta[field], summary[field])
                flags = []
                for name, refs in (
                    ("comparisons", self.original),
                    ("refined_comparisons", self.first),
                ):
                    actual = {s: study.compare(fields, ref) for s, ref in refs.items()}
                    self.check_value(actual, summary[name])
                    flags.append(all(x["both_within"] for x in actual.values()))
                    if q == 12:
                        for ratios in actual.values():
                            self.assertTrue(ratios["slip"]["within"])
                            self.assertFalse(
                                ratios["own_active_signed_integral"]["within"]
                            )
                self.assertEqual(flags, [q not in (10, 12), q != 12])
                self.assertEqual(summary["both_shifts_within"], flags[0])
                self.assertEqual(summary["all_four_within"], all(flags))
                self.assertFalse(summary["continuum_certified"])
                self.assertIsNone(summary["full_history_relative_upper"])

    def test_six_comparisons_keep_the_original_failures(self):
        for q in range(10, 17):
            with self.subTest(order=q):
                meta, data = study.read_level(HERE, q, self.clock, self.base)
                result = driver.summarize(
                    meta, data, self.base, self.original, all_references=True
                )
                self.assertEqual(result["schema"], "wet-joint-single-order/3")
                self.assertEqual(result["second_reference_sha256"], driver.SECOND_SHA)
                original = read(HERE / f"q{q}" / "summary.json")
                for name in ("comparisons", "refined_comparisons"):
                    self.check_value(result[name], original[name])
                for sign, fields in self.second.items():
                    pair = study.compare(data, fields)
                    self.check_value(pair, result["second_comparisons"][sign])
                    self.assertTrue(pair["slip"]["within"])
                    self.assertEqual(
                        pair["own_active_signed_integral"]["within"], q != 12
                    )
                self.assertEqual(result["all_six_within"], q not in (10, 12))
                self.assertFalse(result["continuum_certified"])
                self.assertIsNone(result["full_history_relative_upper"])

    def test_no_single_reference_can_decide_a_pair(self):
        meta, data = study.read_level(HERE, 16, self.clock, self.base)
        with self.assertRaises(ValueError):
            driver.summarize(meta, data, self.base, {"plus": self.original["plus"]})
        for second in (False, True):
            with self.assertRaises(ValueError):
                driver.extra_checks(
                    {}, data, {"minus": self.first["minus"]}, second=second
                )


if __name__ == "__main__":
    unittest.main()
