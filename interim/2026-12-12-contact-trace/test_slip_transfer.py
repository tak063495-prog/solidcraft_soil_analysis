import unittest
from fractions import Fraction

import numpy as np
from slip_transfer import HASHES, OUT, PIN, REFINED, bounds, ceil_root, digest, load


class Transfer(unittest.TestCase):
    def test_upper_root(self):
        for n in (0, 1, 10**30):
            self.assertEqual(ceil_root(Fraction(n * n)), n)
            self.assertEqual(ceil_root(Fraction(n * n) + Fraction(1, 10**50)), n + 1)
        with self.assertRaises(ValueError):
            ceil_root(Fraction(-1))

    def test_paired_columns_and_budget(self):
        w = np.zeros(25, object)
        w[:2] = 3, 4
        measured = bounds(w, 1, 1, Fraction(2))
        self.assertEqual(measured["ratio_1e-18"], 6000000)
        self.assertEqual(measured["slip_l2_1e-18_m2"], 16)
        self.assertLess(bounds(w, 1, 100, Fraction(2))["remaining_strict_1e-18"], 0)
        w[0] = -1
        with self.assertRaises(ValueError):
            bounds(w, 1, 1, Fraction(2))

    def test_only_history_error_is_bounded(self):
        data = load(OUT)
        self.assertEqual(digest(REFINED), PIN)
        self.assertEqual(data["source"], PIN)
        self.assertEqual(data["step"], 831)
        for s in HASHES:
            row = data["sides"][s]
            self.assertEqual(row["old_cells"], 290)
            self.assertEqual(row["old_error_1e-18_m"], 277344)
            self.assertEqual(row["ratio_1e-18"], 25434513)
            self.assertEqual(row["remaining_strict_1e-18"], 74565487)
            self.assertNotIn("status", row)
