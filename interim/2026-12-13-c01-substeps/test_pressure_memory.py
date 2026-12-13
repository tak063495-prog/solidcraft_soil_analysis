"""Check the stage boundaries and exact cancellation signs on elementary histories."""

import unittest

import numpy as np
from pressure_memory import HERE, KEYS, PAIRS, RUNS, read, sha, split, study, verify


class MemoryTests(unittest.TestCase):
    def test_preload_and_opening(self):
        # A=2, B=-4, C=1, D=3, E=-1. Gap=1, changed gap=-2.
        work = np.array([[2], [-1], [1]], dtype=object)
        cap = np.array([[8], [4], [7]], dtype=object)
        report, variants = split(work, cap, 1)
        self.assertEqual([v.item() for v in variants], [1, -2, 5, 2])
        self.assertEqual(
            report["terms"],
            {
                "self": -9,
                "pre_opening": -12,
                "opening_cap": 24,
                "opening_other": -6,
                "recontact_other": 6,
            },
        )
        self.assertEqual(report["change"], 3)
        self.assertEqual(report["cap_cosine"], -1)

    def test_slices_and_zero_cosine(self):
        data = np.zeros((3, 2, 8, 1, len(KEYS)))
        for key in ("work", "pressure"):
            data[0, :, 4:, 0, KEYS.index(key)] = 1
            data[0, :, 6:, 0, KEYS.index(key)] = 0
            data[0, 1, 7, 0, KEYS.index(key)] = 0.5
        output = study(data, 2)
        self.assertEqual(output["control"]["pairs"]["coarse"]["change"], 2)
        self.assertEqual(output["weighted"]["pairs"]["coarse"]["change"], 1.75)
        self.assertIsNone(output["weighted"]["variants"]["original"]["cosine"])
        self.assertIsNone(output["control"]["pairs"]["fine"]["cap_cosine"])
        data[0, 1, 5, 0, 0] = 1
        with self.assertRaisesRegex(ValueError, "incompatible"):
            study(data, 2)

    def test_archived_report(self):
        data = read(HERE / "pressure-memory.json")
        path = HERE / "local-work.json"
        self.assertEqual(data["source"], sha(path))
        old = read(path)
        verify(data["runs"], old)
        for run in RUNS:
            cases = data["runs"][run]
            variants = cases["variants"]
            for i, key in enumerate(PAIRS):
                row = cases["pairs"][key]
                a = variants["original"]["norms"][i]
                b = variants["without_recontact"]["norms"][i]
                self.assertAlmostEqual(b * b - a * a, row["change"], delta=1e-22)
                self.assertAlmostEqual(
                    sum(row["terms"].values()), row["change"], delta=1e-22
                )
                self.assertAlmostEqual(sum(row["by_point"]), row["change"], delta=1e-22)
                self.assertEqual(len(row["by_point"]), 32)
                self.assertLess(row["cap_cosine"], 0)
                self.assertGreater(row["terms"]["opening_cap"], row["change"])
                self.assertGreater(b, a)
                self.assertLess(variants["without_both"]["norms"][i], 0.1 * a)
        old["pairs"]["fine"]["norms"][1] = 0
        with self.assertRaisesRegex(ValueError, "different reference"):
            verify(data["runs"], old)
