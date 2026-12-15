"""Verify both signed changes, including the 13-interval tail of the shear history."""

import unittest

import numpy as np
from bridge_residual import BRIDGE, OUT, PIN, reaction_parts, read, sha


class Residual(unittest.TestCase):
    def test_balances_and_directions(self):
        data = read(OUT)
        self.assertEqual(sha(BRIDGE), PIN)
        lower = read(BRIDGE)["cases"]["lower"]
        self.assertEqual(data["limits"], [168, 188, 244])
        for pair, item in data["reaction"].items():
            self.assertEqual(len(item["samples"]), 256)
            self.assertEqual(len(item["nodes"]), 54)
            self.assertEqual(sum(item["nodes"]), item["total"])
            self.assertEqual(sum(item["samples"]), item["total"])
            self.assertEqual(sum(map(sum, item["parts"].values())), item["total"])
            self.assertEqual(item["total"] > 0, pair == "coarse")
            ref = lower["work"]["baseline"][pair]
            terms = data["shear"][pair]["parts"]
            for stage, values in ref["sources"]["shear"].items():
                self.assertEqual(
                    [sum(row[stage][j] for row in terms.values()) for j in (0, 1)],
                    values,
                )
        s = data["shear"]["coarse"]
        tail = sum(map(sum, s["parts"]["changed_tail"].values()))
        self.assertAlmostEqual(
            tail * 1e12 / 2 ** s["denominator_power"], 362.807619, places=6
        )

    def test_missing_reaction_axis(self):
        with self.assertRaisesRegex(ValueError, "recontact fields"):
            reaction_parts(np.zeros((2, 3, 256, 54, 2)), [])
