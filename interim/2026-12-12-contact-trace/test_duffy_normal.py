"""Keep exact and clipped bounds distinct and preserve the fixed thresholds."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from duffy_normal import rational_rows, summarize
from pressure_partial import enclose


class NormalCoverage(unittest.TestCase):
    def setUp(self):
        self.rows = [
            (1, "compression", 0, 1, True, True),
            (2, "partial", 1, None, True, None),
            (3, "open", 0, 0, False, True),
            (4, "undecided", 6, None, True, None),
        ]
        self.clock = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [2, 1, 0]])
        self.checks = np.zeros((4, 5))
        self.checks[[0, 1, 3], 2] = 1e-10
        self.item = {
            "step": 2,
            "depth": 11,
            "center_change_1e-18_kn": 1,
            "radius_1e-18_kn": 199999999,
            "reported_ratio": 0.0,
            "norm_floor_kn": 2,
            "upper_1e-15": 100000,
            "below_with_normal_only": False,
        }

    def report(self, items=None):
        return summarize(
            self.rows, [self.item] if items is None else items, self.checks, self.clock
        )

    def test_strict_boundary_and_undecided(self):
        info = self.report()
        self.assertEqual(info["all"]["unconfirmed"], [2, 4])
        self.assertEqual(info["all"]["prior_unconfirmed"], 3)
        self.assertEqual(info["all"]["below_with_normal_only"], 2)
        self.assertEqual(info["stages"]["shear"]["partial_depths"], {"11": 1})
        self.assertIsNone(info["stages"]["open"]["peak_upper_1e-15"])

    def test_decide_before_rounding(self):
        self.item["radius_1e-18_kn"] -= 1
        self.item["below_with_normal_only"] = True
        info = self.report()["all"]
        self.assertEqual(info["peak_upper_1e-15"], {"step": 2, "value": 100000})
        self.assertEqual(info["unconfirmed"], [4])

    def test_mismatched_or_missing_rows(self):
        for items in [[], [self.item, self.item], [{**self.item, "step": 1}]]:
            with self.assertRaisesRegex(ValueError, "duplicate"):
                self.report(items)
        self.checks[1, 1] = 1e-12
        with self.assertRaisesRegex(ValueError, "mismatched partial"):
            self.report()

    def test_tampered_upper_or_decision(self):
        with self.assertRaisesRegex(ValueError, "decision"):
            self.report([{**self.item, "below_with_normal_only": True}])
        with self.assertRaisesRegex(ValueError, "estimate"):
            self.report([{**self.item, "upper_1e-15": 99999}])
        self.rows[3] = (4, "undecided", 6, None, True, True)
        with self.assertRaisesRegex(ValueError, "undetermined"):
            self.report()

    def test_partial_grid(self):
        for steps in ([], [1, 1], [0], [2, 1], [5]):
            with self.assertRaisesRegex(ValueError, "wrong partial steps"):
                enclose(
                    None,
                    self.clock,
                    self.clock,
                    self.checks,
                    None,
                    None,
                    None,
                    None,
                    steps,
                    10,
                    None,
                )

    def test_cooperative_stop(self):
        with TemporaryDirectory() as root:
            stop = Path(root) / "stop"
            stop.touch()
            with self.assertRaises(InterruptedError):
                rational_rows(self.clock, self.checks, None, None, None, stop)
            with self.assertRaises(InterruptedError):
                enclose(
                    None,
                    self.clock,
                    self.clock,
                    self.checks,
                    None,
                    None,
                    None,
                    None,
                    [2],
                    10,
                    stop,
                )
