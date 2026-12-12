"""Regression checks against the included four native solves and both P8 histories."""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys
import unittest
import tempfile
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_wet_joint_quadrature as study
import run_wet_joint_quadrature as driver


class StudyTests(unittest.TestCase):
    def test_intermediate_orders_do_not_replace_original_comparison(self):
        self.assertEqual(study.ORDERS, (10, 16, 24, 32))
        self.assertEqual(driver.SINGLE_ORDERS, (*range(10, 17), 24, 32))
        for q in (9, 17, 10.0, True, "12"):
            with self.subTest(q=q), self.assertRaisesRegex(ValueError, "unsupported"):
                driver.measure(HERE, Path("unused"), q)

    @classmethod
    def setUpClass(cls):
        cls.base, cls.clock, cls.refs = study.references()
        cls.saved = json.loads((HERE / "comparison.json").read_text())

    def same(self, a, b):
        if isinstance(a, dict):
            self.assertEqual(set(a), set(b))
            for key in a:
                self.same(a[key], b[key])
        elif isinstance(a, list):
            self.assertEqual(len(a), len(b))
            for x, y in zip(a, b, strict=True):
                self.same(x, y)
        elif isinstance(a, float):
            self.assertTrue(math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-22), (a, b))
        else:
            self.assertEqual(type(a), type(b))
            self.assertEqual(a, b)

    def test_archived_scores(self):
        result = study.assess(HERE)
        prior = deepcopy(self.saved)
        self.assertTrue(prior.pop("raw_files_checked"))
        self.assertFalse(result.pop("raw_files_checked"))
        self.same(result, prior)
        self.assertEqual(result["threshold"], 0.001)
        self.assertEqual(
            [v["both_shifts_within"] for v in result["levels"]],
            [False, True, True, True],
        )
        self.assertFalse(result["continuum_certified"])
        self.assertIsNone(result["full_history_relative_upper"])

    def test_four_comparisons_keep_original_failures(self):
        refined = json.loads((driver.REFINED / "comparison.json").read_bytes())
        with patch.object(driver, "raw_inputs"):
            for row in refined["levels"]:
                q = row["order"]
                legacy = driver.measure(HERE, Path("unused"), q)
                result = driver.measure(HERE, Path("unused"), q, refined=True)
                self.assertEqual(legacy["schema"], "wet-joint-single-order/1")
                self.assertNotIn("refined_comparisons", legacy)
                self.assertEqual(result["schema"], "wet-joint-single-order/2")
                self.assertEqual(result["comparisons"], legacy["comparisons"])
                self.same(result["refined_comparisons"], row["ratios"])
                self.assertEqual(result["all_four_within"], q != 10)
                self.assertIsNone(result["full_history_relative_upper"])
                self.assertFalse(result["continuum_certified"])
                if q == 10:
                    self.assertTrue(
                        all(
                            r["both_within"]
                            for r in result["refined_comparisons"].values()
                        )
                    )
                    self.assertFalse(result["both_shifts_within"])

    def test_negative_control_repeat(self):
        control = json.loads((HERE / "q10/cli-refined.json").read_bytes())
        self.assertFalse(control["all_four_within"])
        with patch.object(driver, "raw_inputs"):
            prior = driver.measure(HERE, Path("unused"), 10, refined=True)
        self.assertNotEqual(prior.pop("solver_sha256"), control.pop("solver_sha256"))
        self.same(prior, control)

    def test_refinement_cannot_omit_or_substitute_a_sign(self):
        refs = driver.refined_references(self.base)
        with self.assertRaises(ValueError):
            driver.extra_checks(
                {"both_shifts_within": True}, self.base, {"plus": refs["plus"]}
            )
        with (
            patch.dict(driver.REFINED_SHA, {"minus": driver.REFINED_SHA["plus"]}),
            self.assertRaises(ValueError),
        ):
            driver.refined_references(self.base)
        damaged = deepcopy(refs)
        damaged["minus"]["slip"] *= 1.1
        result = driver.extra_checks(
            {"both_shifts_within": True}, refs["plus"], damaged
        )
        self.assertFalse(result["all_four_within"])

    def test_cli_repeat_after_observer_build(self):
        original, repeat = [
            json.loads((HERE / "q16" / name).read_text())
            for name in ("cost.json", "cli-repeat.json")
        ]
        self.assertNotEqual(original.pop("solver_sha256"), repeat.pop("solver_sha256"))
        self.assertTrue(min(original.pop("seconds"), repeat.pop("seconds")) > 0)
        self.assertEqual(original, repeat)

    def test_dense_scores(self):
        dense = json.loads((HERE / "dense.json").read_text())
        self.assertFalse(dense["continuum_certified"])
        self.assertEqual(
            [dense[k] for k in ("points", "steps", "anchors")], [2912, 4156, 448]
        )
        old = json.loads((study.P8 / "physical-bands.json").read_text())
        for sign in self.refs:
            for q in study.ORDERS:
                row = dense["comparisons"][f"q{q}_vs_{sign}"]
                bands = row["anchors"]
                for k in ("error_squared", "reference_squared"):
                    self.assertAlmostEqual(
                        sum(
                            bands[x][k]
                            for x in ("west", "east", "south", "north", "interior")
                        ),
                        bands["all"][k],
                        places=15,
                    )
                for label, band in bands.items():
                    self.assertAlmostEqual(
                        math.sqrt(band["error_squared"] / band["reference_squared"]),
                        band["relative"],
                        places=14,
                    )
                    if q == 10:
                        self.assertAlmostEqual(
                            band["relative"],
                            old[sign][label]["slip"]["relative"],
                            places=12,
                        )
                a, b = np.sum(row["by_stage_squared"], axis=0)
                self.assertAlmostEqual(
                    math.sqrt(a / b), row["all_steps_weighted"]["relative"], places=14
                )
                if q > 10:
                    self.assertLess(
                        max(x["relative"] for x in bands.values()), study.LIMIT
                    )
                    self.assertLess(row["all_steps_weighted"]["relative"], study.LIMIT)

    def test_replay_cannot_masquerade_as_raw_check(self):
        with self.assertRaises(FileNotFoundError):
            driver.measure(HERE, Path("missing"), 16)
        with (
            tempfile.TemporaryDirectory() as d,
            patch.object(driver.subprocess, "run") as launch,
        ):
            with self.assertRaises(FileExistsError):
                driver.solve(Path(d), Path(__file__), 16)
            with self.assertRaises(ValueError):
                driver.solve(Path(d), Path(__file__), 0)
            launch.assert_not_called()

    def test_original_failures_and_quadrature_weights(self):
        original = json.loads((study.P8 / "comparison.json").read_text())
        for sign, ref in self.refs.items():
            actual = study.compare(self.base, ref)
            for k in ("slip", "own_active_signed_integral"):
                self.assertAlmostEqual(
                    actual[k]["relative"],
                    original[sign]["bands"]["all"][k]["relative"],
                    places=14,
                )
            self.assertFalse(actual["slip"]["within"])
            self.assertTrue(actual["own_active_signed_integral"]["within"])

    def test_independent_elementwise_sum(self):
        for q in study.ORDERS:
            _, data = study.read_level(HERE, q, self.clock, self.base)
            for ref in self.refs.values():
                measured = study.compare(data, ref)
                for key, name in [
                    ("slip", "slip"),
                    ("signed_area_integral", "own_active_signed_integral"),
                ]:

                    def square(v):
                        return math.fsum(
                            float(x)
                            for x in np.ravel(
                                np.sum(v * v, axis=-1)
                                * (ref["weight"] if key == "slip" else 1)
                            )
                        )

                    relative = math.sqrt(
                        square(data[key] - ref[key]) / square(ref[key])
                    )
                    self.assertAlmostEqual(
                        relative, measured[name]["relative"], places=15
                    )

    def test_slip_and_signed_integral_have_separate_gates(self):
        a = deepcopy(self.base)
        a["slip"] *= 1.0011
        result = study.compare(a, self.base)
        self.assertFalse(result["both_within"])
        self.assertTrue(result["own_active_signed_integral"]["within"])
        b = deepcopy(self.base)
        b["signed_area_integral"] *= -1
        result = study.compare(b, self.base)
        self.assertTrue(result["slip"]["within"])
        self.assertEqual(result["own_active_signed_integral"]["relative"], 2.0)
        self.assertFalse(result["both_within"])

    def test_refuse_wrong_geometry_nonfinite_or_missing_rows(self):
        for k in ("parent", "weight", "position", "signed_area_integral", "slip"):
            a = deepcopy(self.base)
            a[k].flat[0] = 9 if k == "parent" else np.nan
            with self.assertRaises(ValueError):
                study.compare(a, self.base)
            a[k] = a[k][1:]
            with self.assertRaises(ValueError):
                study.compare(a, self.base)
        empty = dict(self.base, slip=np.zeros_like(self.base["slip"]))
        with self.assertRaises(ValueError):
            study.compare(self.base, empty)

    def test_refuse_changed_clock_force_linear_and_yield(self):
        meta = json.loads((HERE / "q16/cost.json").read_text())
        data = study.arrays(HERE / "q16/increments.npz", meta["increments_sha256"])
        values = data["phase_t_fullforce_linear_yield_iterations"]
        for column, wrong in enumerate([2, 0.375, 1e-10, 1.01e-10, 1.01e-8, 60]):
            x = values.copy()
            x[0, column] = wrong
            with self.assertRaises(ValueError):
                study.check_steps(x, self.clock, meta)
        with self.assertRaises(ValueError):
            study.arrays(HERE / "q24/increments.npz", meta["increments_sha256"])

    def test_reject_missing_replay_or_wrong_history(self):
        d = HERE / "q24"
        meta = json.loads((d / "cost.json").read_text())
        row = json.loads((d / "material.json").read_text())
        for key, value in [
            ("increments", 4155),
            ("order", 16),
            ("max_slip_difference_m", 1e-12),
            ("max_traction_difference_kpa", float("nan")),
            ("steps_sha256", "other"),
        ]:
            with self.assertRaises(ValueError):
                study.check_material(dict(row, **{key: value}), meta)


if __name__ == "__main__":
    unittest.main()
