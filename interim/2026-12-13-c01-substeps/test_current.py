import unittest

import numpy as np
from current_audit import change


class Change(unittest.TestCase):
    def test_unmodified(self):
        x = np.array([[1, 3], [0, 4]])
        self.assertEqual(
            change(x, x),
            {
                "changed_components": 0,
                "first_changed_grid_index": None,
                "peak_absolute_change": 0.0,
                "peak_grid_index": None,
            },
        )

    def test_first_and_peak(self):
        a = np.zeros((4, 2, 2))
        b = a.copy()
        b[1, 1, 1] = 0.4
        b[2, 0, 0] = -3
        self.assertEqual(
            change(a, b),
            {
                "changed_components": 2,
                "first_changed_grid_index": 1,
                "peak_absolute_change": 3.0,
                "peak_grid_index": 2,
            },
        )

    def test_classification(self):
        a = np.array([0, 2, 0], dtype=np.uint8)
        self.assertEqual(
            change(a, a + 1, True),
            {"changed_components": 3, "first_changed_grid_index": 0},
        )

    def test_invalid(self):
        for x in ([], [1, 2], [np.inf], [np.nan]):
            with self.assertRaises(ValueError):
                change(np.array([1]), np.array(x))
