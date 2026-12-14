"""Cover the three-plane benchmark separately from independent interior extrema."""

import copy
import tempfile
import unittest
from pathlib import Path

import numpy as np
from five_depth import (
    PAGE,
    SHAPE,
    embedded,
    evaluate,
    improvement,
    match,
    render,
    unpack,
    validate_verdict,
)


class FiveDepthTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = embedded(PAGE)
        cls.sites = np.flatnonzero(cls.data["reference"])

    def test_untied_quarter_depth_can_control_the_gap(self):
        u = np.zeros(SHAPE)
        u[1, 0] = [0.003, 0.004]
        u[3, 1] = [-0.007, 0]
        stats = evaluate(u, np.array([0]))
        self.assertEqual(stats["three"]["gap_mm"], 0)
        self.assertAlmostEqual(stats["five"]["gap_mm"], 5)
        self.assertAlmostEqual(stats["all"]["gap_mm"], 7)
        self.assertEqual(stats["all"]["site"], 1)
        u[0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "invalid displacement"):
            evaluate(u, np.array([0]))

    def test_only_comparable_progress_is_paired(self):
        cases = copy.deepcopy(self.data["cases"])
        self.assertEqual(len(self.sites), 661)
        self.assertEqual([p["progress"] for p in match(cases)[:3]], [0.25, 0.5, 0.75])
        self.assertFalse(self.data["complete"])
        self.assertIsNone(improvement(cases))
        for case in cases:
            self.assertIsNone(case["verdict"])
            self.assertEqual(unpack(case["frames"][0]).shape, SHAPE)
        cases[0]["frames"][1]["progress"] = 0.51
        self.assertEqual([p["progress"] for p in match(cases)[:2]], [0.25, 0.75])
        cases[1]["frames"][0]["rejections"].append([0, 0.5])
        self.assertFalse(match(cases)[0]["same_history"])
        cases[0]["frames"][1]["progress"] = 0.25
        with self.assertRaisesRegex(ValueError, "non-increasing"):
            match(cases)

    def test_held_replay_does_not_pair_unequal_cutbacks_or_award_symmetry(self):
        data = embedded(PAGE.with_name("five-depth-hold.html"))
        self.assertTrue(data["complete"])
        self.assertFalse(data["improvement"])
        self.assertEqual([r["progress"] for r in data["pairs"]], [0.25, 0.5, 0.75, 1.0])
        self.assertFalse(data["pairs"][-1]["same_history"])
        for source, case in zip(self.data["cases"], data["cases"], strict=True):
            self.assertEqual(source["frames"], case["frames"][:3])
            self.assertEqual(case["verdict"]["five_percent_verdict"], "fail")
            self.assertFalse(case["verdict"]["maximum_displacement_error_passed"])
            self.assertTrue(case["verdict"]["depth_variation_passed"])
        a, b = [case["frames"][-1] for case in data["cases"]]
        self.assertLess(b["reflection_mm"], a["reflection_mm"])
        self.assertGreater(b["five"]["gap_mm"], a["five"]["gap_mm"])
        self.assertEqual(b["five"]["planes"], [2, 4])
        self.assertEqual(data["reference"][b["five"]["site"]], 102)

    def test_no_rounded_tie_or_other_regression_is_an_improvement(self):
        def make(x, y, z, passed=True):
            verdict = {
                "displacement_sample_relative_L2_per_depth": {
                    "0.0": x,
                    "0.5": x / 2,
                    "1.0": x / 2,
                },
                "depth_variation_passed": True,
                "maximum_displacement_error_passed": passed,
            }
            frame = {
                "progress": 1.0,
                "generation": None,
                "three": {"gap_mm": y},
                "five": {"gap_mm": z},
            }
            return {"frames": [frame], "verdict": verdict}

        old = make(0.15, 0.07, 0.1)
        self.assertTrue(improvement([old, make(0.14, 0.06, 0.09)]))
        for other in (
            make(0.15, 0.06, 0.09),
            make(0.14, 0.07, 0.09),
            make(0.14, 0.06, 0.1),
            make(0.14, 0.06, 0.09, False),
        ):
            self.assertFalse(improvement([old, other]))
        bad = make(0.14, 0.06, 0.09)
        bad["frames"][0]["progress"] = 0.99
        with self.assertRaisesRegex(ValueError, "unfinished"):
            improvement([old, bad])

    def test_changed_field_metric_and_completion_are_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder) / "case.html"
            for key, value, reason in (
                ("field_sha256", "0" * 64, "modified displacements"),
                ("generation", None, "invalid load"),
                ("reflection_mm", 999.0, "measured spread"),
            ):
                data = copy.deepcopy(self.data)
                data["cases"][0]["frames"][0][key] = value
                dest.write_bytes(render(data))
                with self.assertRaisesRegex(ValueError, reason):
                    embedded(dest)
        with self.assertRaisesRegex(ValueError, "incomplete assessment"):
            validate_verdict(np.zeros(SHAPE), self.sites, {})
