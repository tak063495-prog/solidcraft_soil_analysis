"""Regression checks for carry-over of stage-end differences into the next stage."""

import math
import unittest

import numpy as np
from closed_comparison import BASE, CAPPED
from step_memory import changes, partition, read, sha


class StageMemory(unittest.TestCase):
    def test_start_and_increment_cross_terms(self):
        x = np.array([[[2.0], [4.0]], [[1.0], [0.0]]])
        row = partition(x, np.array([[1.0], [-1.0]]))
        self.assertEqual(
            row["dot_parts"],
            {
                "start_start": -2.0,
                "start_increment": 3.0,
                "increment_start": -4.0,
                "increment_increment": 5.0,
            },
        )
        self.assertEqual(row["dot"], 2.0)
        self.assertEqual(row["end_uniform_projection"], [4.0, 0.0])
        self.assertAlmostEqual(row["increment_cosine"], 5 / math.sqrt(50))
        self.assertIsNone(partition(x * 0, x[:, 0] * 0)["increment_cosine"])
        with self.assertRaisesRegex(ValueError, "invalid grid"):
            partition(x, np.zeros((2, 2)))

    def test_exact_change_is_antisymmetric_and_preserves_earlier_origin(self):
        base = np.array([[3.0, 6.0], [2.0, 4.0], [1.0, 2.0]])[:, :, None]
        trial = base.copy()
        trial[0] += 0.5
        trial[1, 1] += 0.25
        series = ("first", "second")
        a = changes(base, trial, series, 1)
        b = changes(trial, base, series, 1)
        # (2.25 * 2.25) - (2 * 2) = 1.0625. The entire effect comes
        # from the first interval when the middle perturbation cancels.
        self.assertEqual(a["second"]["dot_change"], 1.0625)
        self.assertEqual(a["second"]["by_origin"]["first"], [1.0625, 0.0])
        self.assertEqual(a["second"]["by_origin"]["second"], [-0.53125, 0.53125])
        for stage in series:
            self.assertEqual(int(a[stage]["numerator"]), -int(b[stage]["numerator"]))
            self.assertEqual(
                a[stage]["denominator_power_of_two"],
                b[stage]["denominator_power_of_two"],
            )
        with self.assertRaisesRegex(ValueError, "incompatible grids"):
            changes(base, trial, ("a", "a"), 1)
        trial[0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "incompatible grids"):
            changes(base, trial, series, 1)

    def test_unrounded_small_shift(self):
        base = np.zeros((3, 1, 1))
        trial = np.array([[[1.0]], [[2.0**-60]], [[0.0]]])
        row = changes(base, trial, ("one",), 1)["one"]
        # Floating subtraction rounds the first level difference to one.
        self.assertEqual(trial[0, 0, 0] - trial[1, 0, 0], 1.0)
        self.assertEqual(row["denominator_power_of_two"], 121)
        self.assertEqual(int(row["numerator"]), 2 * (2**60 - 1))

    def test_recorded_failures_are_not_rescored(self):
        record = read(CAPPED.with_name("closed-carry.json"))
        self.assertEqual(record["base_sha256"], sha(BASE))
        self.assertEqual(record["trial_sha256"], sha(CAPPED))
        for stage, change in record["change"].items():
            terms = change["by_origin_numerators"]
            self.assertEqual(
                sum(sum(map(int, v)) for v in terms.values()), int(change["numerator"])
            )
            self.assertEqual(
                change["dot_change"],
                int(change["numerator"]) / (1 << change["denominator_power_of_two"]),
            )
            if stage in ("reverse", "return"):
                before, after = record["original"][stage], record["trial"][stage]
                self.assertGreater(before["dot"], 0)
                self.assertLess(after["dot"], 0)
                self.assertGreater(after["increment_cosine"], 0.99)
                self.assertFalse(after["meets"])
                self.assertLess(
                    abs(
                        sum(change["by_origin"]["recontact"]) / change["dot_change"] - 1
                    ),
                    0.0002,
                )


if __name__ == "__main__":
    unittest.main()
