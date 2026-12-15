"""Pin the unresolved first pass separately from any later refinement."""

import unittest

import numpy as np
from chain_balance import ATTO, LIMIT, digest, load, output, overlap
from direction_balance import ANGULAR, PROJECTED, certificate

FIRST_PASS = "28935a1527f72c31f2fbd15d665e359f4cd0c8cb9c5a1988874b56bfe8ef7b3a"


class FirstProjected(unittest.TestCase):
    def test_841_first_pass(self):
        self.assertEqual(digest(output(841)), FIRST_PASS)
        initial = load(output(841))
        old = load(output(840))
        self.assertEqual(initial["step"], 841)
        self.assertEqual(initial["prior"], digest(output(840)))
        self.assertEqual(initial["source"], old["source"])
        self.assertEqual(initial["angular"], ANGULAR)
        self.assertEqual(initial["direction"], PROJECTED)
        self.assertEqual(initial["units"], ATTO)
        self.assertEqual(initial["contraction_space"], "paired_loads")
        self.assertEqual(set(initial["sides"]), {"plus", "minus"})
        for side, cert in certificate(841).items():
            with self.subTest(side=side):
                row = initial["sides"][side]
                self.assertEqual(row["record"], cert["record"])
                self.assertEqual(row["incoming"], cert["incoming"])
                self.assertTrue(
                    np.all(
                        np.array(row["outgoing"], object)
                        >= old["sides"][side]["outgoing"]
                    )
                )
                self.assertEqual(len(row["correction"]), 600)
                self.assertLess(
                    row["change_upper"] + row["corrected_error_upper"], 10**9
                )
                self.assertTrue(0 < row["factor_ppb"] < 10**9)
                for k in ("saved", "before"):
                    self.assertEqual(row[k]["status"], "exceeds")
                    self.assertGreater(row[k]["lower"], ATTO * LIMIT)
                overlap(row["coarse"], row["after"])
                for k in ("coarse", "after"):
                    self.assertEqual(row[k]["history_upper"], cert["directional_upper"])
                final = row["after"]
                self.assertEqual(final["status"], "unresolved")
                self.assertLess(final["lower"], ATTO * LIMIT)
                self.assertGreater(final["upper"], ATTO * LIMIT)
                self.assertGreater(
                    final["center_floor"] + final["history_upper"], ATTO * LIMIT
                )
                self.assertEqual(
                    final["upper"],
                    final["center_floor"]
                    + 1
                    + final["radius_upper"]
                    + final["history_upper"],
                )
