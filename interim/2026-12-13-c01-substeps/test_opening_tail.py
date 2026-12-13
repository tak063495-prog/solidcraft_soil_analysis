import unittest

import numpy as np
from opening_tail import attribute


class OpeningTailTests(unittest.TestCase):
    def test_frozen_work_counted_at_origin(self):
        values = np.zeros((2, 3, 4, 6, 1))
        values[1, 0, 1, 2:] = 3.0
        values[1, 0, 3, 2:] = 3.0
        report = attribute(values, 3)
        self.assertEqual(report["margin"], [0.0, 36.0])
        self.assertEqual(report["repeat_count"], 3)
        self.assertEqual(report["components"], [0.0, 36.0, 0.0, 0.0])
        self.assertEqual(report["tail_change"], 27.0)
        self.assertEqual([r["origin"] for r in report["updates"]], [0.0, 36.0, 0.0])
        self.assertEqual([r["observed"] for r in report["updates"]], [0.0, 9.0, 9.0])

    def test_middle_level_changes_both_distances(self):
        values = np.zeros((2, 3, 4, 4, 2))
        values[:, 0, 3, 1:, 0] = 5.0
        values[:, 2, 3, 1:, 0] = 1.0
        values[1, 1, 3, 1:, 0] = 2.0
        report = attribute(values, 2)
        self.assertEqual(report["margin"], [72.0, 24.0])
        self.assertEqual(report["levels"], [0.0, -48.0, 0.0])
        self.assertEqual(report["components"], [0.0, 0.0, 0.0, -48.0])
        self.assertEqual(report["by_point"], [-48.0, 0.0])

    def test_exact_component_closure(self):
        rng = np.random.default_rng(7)
        values = rng.uniform(size=(2, 3, 4, 10, 4))
        values[1, :, :, 0] = values[0, :, :, 0]
        values[:, :, :, 6:] = values[:, :, :, 5:6]
        report = attribute(values, 5)
        exact = report["exact"]
        self.assertEqual(
            sum(int(v) for row in exact["levels_components"] for v in row),
            int(exact["after"]) - int(exact["before"]),
        )
        values[1, 0, 1, 7, 2] += 1
        with self.assertRaisesRegex((ValueError, AssertionError), "work changes"):
            attribute(values, 5)

    def test_unchanged(self):
        report = attribute(np.zeros((2, 3, 4, 2, 1)), 1)
        self.assertEqual(report["margin"], [0.0, 0.0])
        self.assertIsNone(report["origin_extremes"]["negative"])
