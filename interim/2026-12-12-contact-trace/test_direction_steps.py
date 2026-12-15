"""Stored continuous-face checks after enabling directional carry and angular integration."""

import unittest
from fractions import Fraction

import numpy as np
from angular_refine import OUT as ANGLE_CHECK
from chain_balance import ATTO, LIMIT, geometry, integers, load, output, overlap
from chain_bounds import history_ratio
from direction_balance import ANGULAR, DIRECTION, OUT, attenuate, digest


class FurtherSteps(unittest.TestCase):
    def test_verified_continuation(self):
        self.assertEqual(digest(OUT), DIRECTION)
        self.assertEqual(digest(ANGLE_CHECK), ANGULAR)
        g = geometry()
        f, q = integers(g.load)
        scale = Fraction(f @ f, q * q)
        for step in (838, 839, 840):
            checked = load(output(step))
            old = load(output(step - 1))
            self.assertEqual(checked["step"], step)
            self.assertEqual(checked["prior"], digest(output(step - 1)))
            self.assertEqual(checked["source"], load(ANGLE_CHECK)["source"])
            self.assertEqual(checked["direction"], DIRECTION)
            self.assertEqual(checked["angular"], ANGULAR)
            self.assertEqual(checked["contraction_space"], "paired_loads")
            for side in ("plus", "minus"):
                with self.subTest(step=step, side=side):
                    row = checked["sides"][side]
                    before = old["sides"][side]
                    self.assertEqual(row["record"], before["record"])
                    self.assertEqual(len(row["correction"]), 600)
                    self.assertLess(
                        row["change_upper"] + row["corrected_error_upper"], 10**9
                    )
                    self.assertLess(row["factor_ppb"], 10**9)
                    outgoing = np.array(before["outgoing"], object)
                    incoming = attenuate(outgoing, load(OUT)["sides"][side]["rate_ppb"])
                    self.assertEqual(incoming.tolist(), row["incoming"])
                    self.assertTrue(np.all(row["outgoing"] >= outgoing))
                    self.assertEqual(
                        history_ratio(incoming, scale), row["after"]["history_upper"]
                    )
                    overlap(row["coarse"], row["after"])
                    for key in ("saved", "before"):
                        self.assertGreater(row[key]["lower"], ATTO * LIMIT)
                        self.assertEqual(row[key]["status"], "exceeds")
                    self.assertLess(row["after"]["upper"], ATTO * LIMIT)
                    self.assertEqual(row["after"]["status"], "below")
