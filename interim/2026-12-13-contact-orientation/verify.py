"""Recompute the saved comparisons and the split of each integral difference."""

import unittest

import numpy as np
from compare_rules import DEFAULT, HERE, RULES, read, study, summary, validate_fixed

ORDERS = (10, 11, 12, 16)


class Effects(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.actual = {q: summary(HERE / f"q{q}", q) for q in ORDERS}

    def compare_value(self, actual, expected):
        if isinstance(expected, float):
            np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-29)
        elif isinstance(expected, dict):
            self.assertEqual(actual.keys(), expected.keys())
            for key, value in expected.items():
                self.compare_value(actual[key], value)
        elif isinstance(expected, list):
            for a, b in zip(actual, expected, strict=True):
                self.compare_value(a, b)
        else:
            self.assertEqual(actual, expected)

    def test_reproduce_all_comparisons(self):
        for q, data in self.actual.items():
            self.compare_value(data, read(HERE / f"q{q}" / "comparison.json"))
            self.assertEqual(data["threshold"], 0.001)
            self.assertIsNone(data["full_history_relative_upper"])
            self.assertFalse(data["continuum_certified"])
            self.assertEqual(set(data["rules"]), set(RULES))
            for name, item in data["rules"].items():
                with self.subTest(q=q, rule=name):
                    self.assertEqual(
                        item["points"], q * q * (6 if name == "symmetric" else 2)
                    )
                    self.assertEqual(
                        set(item["comparison"]),
                        {
                            f"{n}/{s}"
                            for n in (2660, 10640, 42560)
                            for s in ("plus", "minus")
                        },
                    )
                    self.assertEqual(
                        item["all_six_within"],
                        max(item["maximum_slip"], item["maximum_integral"]) <= 0.001,
                    )
                    if name != "symmetric":
                        self.assertEqual(len(item["by_stage"]), 7)
                        for k in (
                            "total_m3",
                            "fixed_m3",
                            "response_m3",
                            "symmetric_m3",
                        ):
                            np.testing.assert_allclose(
                                np.linalg.norm([r[k] for r in item["by_stage"]]),
                                item["difference"][k],
                                rtol=1e-12,
                            )
                        np.testing.assert_allclose(
                            sum(r["cross_m6"] for r in item["by_stage"]),
                            item["difference"]["cross_m6"],
                            rtol=1e-11,
                            atol=1e-30,
                        )

    def test_original_failure_is_specific_to_orientation_at_q12(self):
        for rule, item in self.actual[12]["rules"].items():
            for pair in item["comparison"].values():
                self.assertLess(pair["slip"], 0.001)
                self.assertEqual(pair["integral"] <= 0.001, rule != "duffy")
        d = self.actual[12]["rules"]["duffy"]
        split = d["difference"]
        self.assertGreater(split["response_m3"], split["fixed_m3"])
        self.assertGreater(split["cross_m6"], 0)
        self.assertGreater(
            d["by_stage"][2]["total_m3"], 40 * d["by_stage"][1]["total_m3"]
        )
        self.assertTrue(
            all(r["all_six_within"] for r in self.actual[11]["rules"].values())
        )

    def test_q10_keeps_both_original_slip_failures(self):
        for rule, row in self.actual[10]["rules"].items():
            for ref, pair in row["comparison"].items():
                fails = rule == "duffy" and ref.startswith("2660/")
                self.assertEqual(pair["slip"] > 0.001, fails)
                self.assertLessEqual(pair["integral"], 0.001)
                self.assertEqual(pair["both_within"], not fails)
            self.assertEqual(row["all_six_within"], rule != "duffy")

    def test_default_order_passes_in_all_orientations(self):
        rules = self.actual[16]["rules"]
        self.assertTrue(all(r["all_six_within"] for r in rules.values()))
        for name in RULES[:3]:
            self.assertLess(
                rules["symmetric"]["maximum_slip"], rules[name]["maximum_slip"]
            )

    def test_wrong_rule_is_detected_even_at_same_point_count(self):
        base, clock, _ = study.references()
        for root in (HERE / "q12" / "rotate-2", DEFAULT):
            with self.assertRaisesRegex(ValueError, "different contact rule"):
                study.read_level(root, 12, clock, base, rule="rotate-1")

    def test_fixed_path_coverage_and_integral(self):
        root = HERE / "q12"
        report = read(root / "fixed.json")
        paths = study.arrays(root / "fixed.npz", report["fixed_sha256"])
        target = study.arrays(
            root / "symmetric/q12/principal.npz",
            report["files"]["symmetric"]["principal"],
        )["signed_area_integral"]
        with self.assertRaises(ValueError):
            validate_fixed(
                report, {k: v for k, v in paths.items() if k != "rotate-2"}, 12, target
            )
        with self.assertRaises(ValueError):
            validate_fixed(report, {**paths, "duffy": paths["duffy"][:-1]}, 12, target)
        with self.assertRaises(ValueError):
            validate_fixed(
                {**report, "maximum_traction_difference_kpa": float("nan")},
                paths,
                12,
                target,
            )
        paths["duffy"][132, 0] += 1e-10
        with self.assertRaises(ValueError):
            validate_fixed(report, paths, 12, target)


if __name__ == "__main__":
    unittest.main()
