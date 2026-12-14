"""Regression checks for the C-02 reclosure comparison and its offline view."""

import unittest

from shift_report import OPEN, OUT, STOP, compare, load, merge, ranges
from shift_view import PAGE, render


class ReclosureReportTests(unittest.TestCase):
    def test_combined_counts_and_denominators(self):
        report, series = compare()
        self.assertEqual(report, load(OUT))
        self.assertFalse(report["continuum_equilibrium_certified"])
        self.assertIsNone(report["absolute_error_upper"])
        for side, first, count, upper, signed in (
            ("plus", 2595, 306, 296207, 2860),
            ("minus", 2537, 437, 309333, 2836),
        ):
            row = report["sides"][side]
            overall = row["groups"]["all"]
            gains = row["gains_field"]
            self.assertEqual(gains[0][0], first)
            self.assertEqual(sum(b - a + 1 for a, b in gains), count)
            self.assertEqual(row["ambiguous_cells"], 0)
            self.assertEqual(row["smaller_field"], 3107)
            self.assertEqual(overall["field_upper_ppb"], upper)
            self.assertEqual(overall["field_bounded"], 2540)
            self.assertEqual(overall["signed_bounded"], signed)
            self.assertEqual(len(series[side]), STOP)
            for index, step in enumerate(series[side], 1):
                if index < OPEN:
                    self.assertEqual(step[2:4], step[4:])
                for old, new in zip(step[2:4], step[4:], strict=True):
                    if old is None:
                        self.assertIsNone(new)
                    else:
                        self.assertLessEqual(new, old)
        self.assertEqual(render(), PAGE.read_bytes())

    def test_tighter_component_only_and_invalid_rows(self):
        old = [(8, 5, 4, 3)] * STOP
        rows = [["plus", str(i), "6", "7", "0"] for i in range(OPEN, STOP + 1)]
        new, _ = merge(old, "plus", rows)
        self.assertEqual(old[OPEN - 1], (8, 5, 4, 3))
        self.assertEqual(new[OPEN - 1], (6, 5, 4, 3))
        self.assertEqual(new[OPEN - 2], old[OPEN - 2])
        with self.assertRaisesRegex(ValueError, "incomplete"):
            merge(old, "plus", rows[:-1])
        with self.assertRaisesRegex(ValueError, "misaligned"):
            merge(old, "minus", rows)
        for values in (["0", "1", "0"], ["6", "-1", "0"], ["1", "1", "-1"]):
            rows[0][2:] = values
            with self.assertRaisesRegex(ValueError, "invalid"):
                merge(old, "plus", rows)
        self.assertEqual(ranges([2, 3, 6, 9, 10]), [[2, 3], [6, 6], [9, 10]])
        self.assertEqual(ranges([]), [])
