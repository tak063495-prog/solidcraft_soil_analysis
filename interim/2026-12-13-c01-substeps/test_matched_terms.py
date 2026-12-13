"""Check signed level contributions and guard against substituted C-01 data."""

import json
import math
import unittest
from fractions import Fraction

import numpy as np
from matched_terms import GRID, HERE, WORK, read, split, verify
from matched_view import checked_data, render


class ResolutionTests(unittest.TestCase):
    def test_exact_blending_and_block_scales(self):
        v = np.zeros((2, 3, 10, 2))
        v[0, 0, 0] = [3, 4]
        v[0, 2, 0] = [0, 3]
        v[1, 1, 0] = [1, 2]
        v[1, 2, 9] = [2.0**-17, 0]
        row = split(v)
        sums = [
            Fraction(int(x), 1 << row["denominator_power"]) for x in row["numerators"]
        ]
        self.assertEqual(sums[0], 16)
        # Both updated differences have the same length at sample 1.
        self.assertEqual(sums[1], -Fraction(1, 2**34))
        self.assertEqual(sums[2:], [-14, -5, 3 - Fraction(1, 2**34)])
        self.assertEqual(sums[1] - sums[0], sum(sums[2:]))
        self.assertEqual(row["worst_sample"], 1)
        self.assertEqual(row["most_negative_level"], 256)
        same = split(np.zeros_like(v))
        self.assertIsNone(same["worst_sample"])
        self.assertIsNone(same["most_negative_level"])
        v[0, 0, 9, 0] = np.nan
        with self.assertRaises(ValueError):
            split(v)

    def test_archive_and_complete_opening(self):
        page = (HERE / "matched.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(render(checked_data(data["counts"])), page)
        self.assertEqual(data["passes"], [154, 146])
        self.assertEqual(len(data["rows"]), 10)
        self.assertEqual(
            data["counts"]["open"], [0] * 10 + [8, 12, 21, 24] + [32] * (GRID - 14)
        )
        self.assertEqual(data["counts"]["recontact"].index(0), 233)
        self.assertEqual(sum(not row["metrics"][1]["meets"] for row in data["rows"]), 8)
        for row in data["rows"]:
            self.assertEqual(row["most_negative_level"], 256)
            self.assertTrue(row["metrics"][0]["meets"])
            self.assertEqual(row["metrics"][1]["meets"], row["field"] == WORK)
            if row["field"] not in (WORK, "endpoint_work"):
                self.assertIn(row["worst_sample"], (6, 7))
                d = [v[1] - v[0] for v in row["samples"]]
                self.assertLess(abs(math.fsum(d[15:])), 1e-9 * abs(math.fsum(d)))
            for value in row["samples"]:
                self.assertTrue(
                    math.isclose(
                        value[1] - value[0],
                        math.fsum(value[2:]),
                        abs_tol=1e-13 * sum(map(abs, value)),
                    )
                )
        data["counts"]["open"][0] = 33
        with self.assertRaisesRegex(ValueError, "point counts"):
            checked_data(data["counts"])

    def test_unchanged_gate_and_altered_margin(self):
        report = read(HERE / "matched.json")
        self.assertFalse(report["matched"]["passed"])
        self.assertEqual(report["matched"]["meets_on_prefix"], 22)
        self.assertTrue(
            all(
                v["within_cap"] and v["complete"]
                for v in report["matched"]["levels"].values()
            )
        )
        row = read(HERE / "matched-terms.json")["rows"][0]
        row["margin"][0] = 0.0
        with self.assertRaisesRegex(ValueError, "squared margin"):
            verify(row, row["metrics"])
