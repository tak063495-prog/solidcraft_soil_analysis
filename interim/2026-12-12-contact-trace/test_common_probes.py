"""Check clock alignment, spatial weights and early slip exceptions."""

import unittest

import numpy as np
from common_probes import HERE, indices, load, ranges, study


class CommonProbeTests(unittest.TestCase):
    def test_zero_and_threshold(self):
        result = ranges([0, 1, 0.001, 0.01, 0], [0, 0, 1, 1, 1], 0.001)
        self.assertEqual(
            [result[k] for k in ("both_zero", "nonzero_over_zero", "within", "over")],
            [1, 1, 2, 1],
        )
        self.assertEqual(result["peak_index"], 3)
        self.assertIsNone(ranges([0], [0], 0.001)["peak_relative"])
        for bad in (np.nan, -1, np.inf):
            with self.assertRaisesRegex(ValueError, "wrong norms"):
                ranges([bad], [1], 0.001)

    def test_changed_observation_clock(self):
        clock = np.column_stack(
            [np.repeat(np.arange(7), 128), np.tile(np.arange(1, 129) / 128, 7)]
        )
        np.testing.assert_array_equal(indices(clock), np.arange(2, 897, 2))
        clock[5] = clock[3]
        with self.assertRaisesRegex(ValueError, "observation times"):
            indices(clock)

    def test_saved_results(self):
        saved = load(HERE / "common-probes.json")
        fresh = study()
        self.assertEqual(fresh, saved)
        for level in fresh["depths"].values():
            for case in level["cases"].values():
                self.assertTrue(case["aggregate"]["both_within"])
                self.assertEqual(case["trajectories"]["within"], 72)
                self.assertEqual(case["changed_status"], 0)
                for name in ("slip", "integral"):
                    samples = case[name]["samples"]
                    self.assertEqual(
                        sum(
                            samples[k]
                            for k in (
                                "both_zero",
                                "nonzero_over_zero",
                                "over",
                                "within",
                            )
                        ),
                        448,
                    )
                    self.assertEqual(samples["over"], len(samples["exceptions"]))
                    self.assertEqual(samples["nonzero_over_zero"], 0)
        for side, slip, area in (
            ("plus", [840], [832, 840, 872]),
            ("minus", [840, 864], [832, 840, 864]),
        ):
            row = fresh["depths"]["6"]["cases"][side]
            for name, expected in (("slip", slip), ("integral", area)):
                self.assertEqual(
                    [e["increment"] for e in row[name]["samples"]["exceptions"]],
                    expected,
                )
