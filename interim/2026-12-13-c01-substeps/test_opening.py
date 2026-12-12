import math
import unittest

import numpy as np
from opening import changed
from opening_audit import GRID, SLIPS, contribution
from transfer import transfer_case
from uniform import HERE, LEVELS, read


class Opening(unittest.TestCase):
    def test_only_minimum_changes(self):
        for n in LEVELS:
            case = changed(n)
            case["settings"]["minimum_increment"] *= 4
            self.assertEqual(case, transfer_case(n))

    def test_repeated_values_and_parent_exclusion(self):
        x = np.zeros((GRID + 1, 32))
        x[0, 0] = 12345
        x[1, 7] = 3
        x[2:, 8] = 4
        pair = contribution([x * 3, x, np.zeros_like(x)], 2)
        self.assertAlmostEqual(
            pair["metrics"]["full"]["fine_norm"], math.sqrt(9 + 255 * 16)
        )
        self.assertEqual(pair["metrics"]["one_tail_value"]["fine_norm"], 5)
        self.assertEqual(pair["metrics"]["transient"]["fine_norm"], 3)
        self.assertEqual(pair["pairs"]["fine"]["largest_point"], 8)
        self.assertEqual(pair["pairs"]["fine"]["parent_norm_m"], 12345)
        self.assertAlmostEqual(
            pair["pairs"]["fine"]["tail_energy_share"], 255 * 16 / (9 + 255 * 16)
        )
        x[-1, 8] = 5
        with self.assertRaisesRegex(ValueError, "changed after full opening"):
            contribution([x, x, x], 2)

    def test_identical_zero_differences_do_not_create_indices(self):
        x = np.zeros((GRID + 1, 32, 3))
        data = contribution([x, x, x], 1)
        self.assertEqual(data["metrics"]["full"]["trend"], "identical")
        self.assertEqual(data["metrics"]["transient"]["trend"], "unobserved")
        self.assertIsNone(data["pairs"]["fine"]["tail_energy_share"])
        self.assertIsNone(data["pairs"]["fine"]["largest_point"])

    def test_original_measurements_remain_withheld(self):
        base = read(HERE / "opening-base.json")
        prior = read(HERE / "transfer.json")["fields"]
        self.assertEqual(base["common_first_open"], 14)
        self.assertEqual(base["repeated_count"], 243)
        self.assertEqual(set(base["levels"]), {str(i) for i in LEVELS})
        for level in base["levels"].values():
            self.assertEqual(level["first_fully_open"], 14)
            self.assertEqual(
                sorted(i for e in level["events"] for i in e["opened"]), list(range(32))
            )
            self.assertEqual(math.ceil(level["events"][-1]["to"] * GRID), 14)
        for k, share in zip(SLIPS, (0.84001653, 0.97155137), strict=True):
            f = base["fields"][k]
            self.assertFalse(prior[k]["by_stage"]["open"]["meets"])
            self.assertEqual(f["metrics"]["full"]["trend"], "withheld")
            for key in ("fine_norm", "coarse_norm", "cosine", "observed_order"):
                self.assertEqual(
                    f["metrics"]["full"][key], prior[k]["by_stage"]["open"][key]
                )
            self.assertAlmostEqual(f["pairs"]["fine"]["tail_energy_share"], share)
            self.assertGreater(f["metrics"]["transient"]["observed_order"], 0)
