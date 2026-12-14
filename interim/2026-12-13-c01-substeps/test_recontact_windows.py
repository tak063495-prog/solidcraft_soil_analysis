"""Do not conflate changes in the sample mask with changes in the field."""

import math
import unittest

import numpy as np
from recontact_carry import OUT as CARRY
from recontact_carry import sha, signed_terms
from recontact_windows import (
    GRID,
    HERE,
    OUT,
    PHASES,
    partition,
    read,
    score,
    status_groups,
)


class RecontactWindows(unittest.TestCase):
    def test_late_failures_are_negative_cross_terms(self):
        data = read(CARRY)
        self.assertEqual(data["trial_sha256"], sha(HERE / "recontact-75.json"))
        self.assertEqual(data["baseline_sha256"], sha(HERE / "opening-75.json"))
        for name in ("baseline", "trial"):
            rows = data[name]["stages"]
            for stage in ("reverse", "reload", "return"):
                row = rows[stage]
                terms = signed_terms(row)
                self.assertEqual(terms, row["terms"])
                self.assertGreater(int(terms["carried"]), 0)
                self.assertGreater(int(terms["added"]), 0)
                self.assertLess(int(terms["mixed"]), 0)
                self.assertEqual(int(row["dot_numerator"]) > 0, name == "baseline")
                self.assertEqual(row["cumulative"]["meets"], name == "baseline")
                self.assertTrue(row["since_end_of_recontact"]["meets"])
                with self.assertRaisesRegex(ValueError, "different dot product"):
                    signed_terms(dict(row, dot_numerator="0"))

    def test_all_histories_use_the_finest_unmodified_time_mask(self):
        status = np.ones((2, 3, GRID, 32), dtype=np.uint8)
        status[0, 2, 0] = 0
        status[0, 2, 1, :3] = 0
        mask, summary = status_groups(status)
        self.assertEqual(list(summary["samples"].values()), [1, 1, GRID - 2])
        self.assertEqual(
            summary["different_from_reference"], [[35, 35, 0], [35, 35, 35]]
        )
        self.assertTrue(mask["partial"][1])
        status[1, 2, -1, 0] = 3
        with self.assertRaisesRegex(ValueError, "point history"):
            status_groups(status)

    def test_redistribution_can_cancel_exactly(self):
        status = np.ones((2, 3, GRID, 32))
        status[:, :, 0] = 0
        status[:, :, 1, 0] = 0
        masks, _ = status_groups(status)
        values = np.zeros((2, 3, GRID, 1))
        values[0, 0, 0] = 2
        values[1, 0, 1] = 2
        values[:, 2, 2] = 5
        expected = [{"coarse_norm": 2, "fine_norm": 5}] * 2
        pairs = partition(values, masks, expected)
        self.assertEqual(pairs["coarse"]["total_change"], 0)
        self.assertEqual(
            [v["relative_contribution"] for v in pairs["coarse"]["groups"].values()],
            [-1, 1, 0],
        )
        self.assertIsNone(pairs["fine"]["largest_absolute_sample"])
        with self.assertRaisesRegex(ValueError, "different recontact norm"):
            partition(values * 2, masks, expected)
        with self.assertRaisesRegex(ValueError, "unbalanced contribution"):
            partition(values, {k: masks[k] for k in PHASES[1:]}, expected)

    def test_observed_time_windows_and_strict_verdict(self):
        data = read(OUT)
        self.assertEqual(data["partial"]["smaller"], 6)
        self.assertEqual(
            data["full"]["trial"],
            score(read(HERE / "recontact-75.json")["recontact_75"]),
        )
        for label, samples in (("partial", [0, 20, 236]), ("full", [228, 5, 23])):
            row = data[label]
            self.assertEqual(list(row["contact"]["samples"].values()), samples)
            self.assertEqual(
                row["candidate"], row["trial"]["passed"] and row["smaller"] == 8
            )
            for name, report in row["by_contact"].items():
                for pair, item in report.items():
                    change = row["comparison"][name]["recontact"][pair]["change"]
                    terms = [
                        g["relative_contribution"] for g in item["groups"].values()
                    ]
                    self.assertAlmostEqual(
                        math.fsum(terms), item["total_change"], places=13
                    )
                    self.assertAlmostEqual(
                        (1 + change) ** 2 - 1, item["total_change"], places=11
                    )
                    self.assertEqual(terms[0], 0)
