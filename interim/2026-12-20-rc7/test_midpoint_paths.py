"""Local refinement must never skip a parent load or rewrite a saved prefix."""

import unittest

import numpy as np
from midpoint_paths import insertion
from segments import schedule


class LocalRefinement(unittest.TestCase):
    def test_multiple_intervals(self):
        levels = np.array([0.0, 0.25, 0.75, 1.0])
        self.assertEqual(schedule(levels, {1, 3}), [0.125, 0.25, 0.75, 0.875, 1.0])
        for wrong in ((0,), (-1,), (4,)):
            with self.assertRaises(ValueError):
                schedule(levels, wrong)
        with self.assertRaises(ValueError):
            schedule(np.array([0.0, 0.5, 0.5, 1.0]), {2})
        with self.assertRaises(ValueError):
            schedule(np.array([0.0, np.nextafter(1.0, 0.0), 1.0]), {2})

    def test_only_midpoint_and_suffix_may_change(self):
        rows = [[0.25, 1, 0], [0.5, 2, 0], [0.75, 3, 0], [1.0, 4, 0]]
        original = {"history": rows}
        correct = [*rows[:2], [0.625, 2.5, 0], [0.75, 3.1, 0], [1.0, 4.1, 0]]
        self.assertEqual(insertion(original, {"history": correct}), [0.5, 0.625, 0.75])
        for i, row in enumerate(
            [
                [0.25, 1.1, 0],
                [0.5, 1.9, 0],
                [0.62, 2.5, 0],
                [0.76, 3.1, 0],
                [0.99, 4.1, 0],
            ]
        ):
            changed = correct.copy()
            changed[i] = row
            with self.assertRaises(ValueError):
                insertion(original, {"history": changed})
