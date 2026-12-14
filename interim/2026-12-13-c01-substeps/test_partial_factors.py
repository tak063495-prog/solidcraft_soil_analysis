"""Distinguish the overlap of independent changes from a true mixed response."""

import unittest

import numpy as np
from factor_view import PAGE, payload, render, unpack
from partial_factors import NAMES, combine, decompose, displayed, terms


class FactorTests(unittest.TestCase):
    def test_cancellation_cannot_disguise_wrong_effect(self):
        entry = displayed(
            (1, terms(np.array([[3], [3], [3], [1]], dtype=object))), [3, 3, 3, 1]
        )
        unpack(entry, [3, 3, 3, 1])
        entry["numerators"][7] = "0"
        with self.assertRaisesRegex(ValueError, "signed effects"):
            unpack(entry, [3, 3, 3, 1])

    def test_four_saved_reports_and_page(self):
        data = payload()
        self.assertEqual(PAGE.read_bytes(), render(data))
        self.assertEqual(len(data["studies"]), 4)
        self.assertEqual(len(data["fields"]), 22)
        for item in data["studies"]:
            score = item["score"]
            self.assertEqual(
                len(score["issues"]), 176 - score["common"] - score["passed"]
            )
            self.assertEqual(score["attempts"], sum(v[-1][0] for v in item["trials"]))
        for sections in data["effects"].values():
            for pair in ("coarse", "fine"):
                opening = sections["open"][pair]
                self.assertEqual(opening["mixed_squared"], 0)
                self.assertEqual(opening["baseline"], opening["recontact"])
                self.assertEqual(opening["open"], opening["both"])
                self.assertGreater(sections["common"][pair]["mixed_squared"], 0)

    def test_additive_change_can_have_nonzero_squared_interaction(self):
        actual = terms(np.array([[1, 0], [2, 1], [3, 0], [4, 1]], dtype=object))
        self.assertEqual(actual, [1, 5, 9, 17, 6, 10, 0, 0, 4, 0])

    def test_pure_mixed_change(self):
        actual = terms(np.array([[3], [3], [3], [1]], dtype=object))
        self.assertEqual(actual, [9, 9, 9, 1, 0, 0, -8, 4, 0, -8])
        with self.assertRaisesRegex(ValueError, "factor levels"):
            terms(np.ones((4, 2)))

    def test_exact_accumulation_across_windows(self):
        data = (
            np.random.default_rng(703)
            .integers(-15, 16, size=(4, 3, 39, 5))
            .astype(float)
        )
        data[:, :, 17:] *= 2.0**-110
        data[:, :, 12:17] *= 2.0**110
        coarse, fine = decompose(data)
        left = decompose(data[:, :, :11])
        right = decompose(data[:, :, 11:])
        for i, entry in enumerate((coarse, fine)):
            self.assertEqual(combine([left[i], right[i]]), entry)
            diffs = data[:, i] - data[:, i + 1]
            row = displayed(entry, [np.linalg.norm(x) for x in diffs])
            self.assertEqual(list(row["values"]), list(NAMES))
            self.assertEqual(entry[1], list(map(int, row["numerators"])))
            self.assertEqual(entry[0], 1 << row["denominator_power"])
            with self.assertRaisesRegex(ValueError, "norm"):
                displayed(entry, [0] * 4)
        with self.assertRaisesRegex(ValueError, "scales"):
            combine([(3, [0] * 10)])
