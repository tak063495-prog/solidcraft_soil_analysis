"""Check the supplemental correction without losing the original uncertain interval."""

import unittest

import numpy as np
from chain_balance import ATTO, LIMIT, digest, load, output, overlap
from direction_balance import RAW_841, REFINED_841, refinement


class Refined841(unittest.TestCase):
    def test_saved_comparison(self):
        raw = refinement(841)
        final = load(REFINED_841)
        self.assertEqual(
            digest(REFINED_841),
            "91b9cafee4362185e44f121af55ca5866b8029414ccb8f17bc3b5974e7556fd3",
        )
        self.assertEqual(final["reference"], RAW_841)
        self.assertEqual(final["contraction_space"], "signed_patches")
        self.assertEqual(final["patch_depth"], 5)
        self.assertEqual(raw["prior"], digest(output(840)))
        for key in raw.keys() - {"sides", "contraction_space"}:
            self.assertEqual(raw[key], final[key])
        for side, b in final["sides"].items():
            a = raw["sides"][side]
            for key in (
                "record",
                "incoming",
                "saved",
                "before",
                "intermediate",
                "second",
                "possible_cells",
            ):
                self.assertEqual(b[key], a[key])
            self.assertEqual(b["refinement"][0], a["coarse"])
            self.assertEqual(len(b["refinement"]), 3)
            self.assertNotEqual(b["correction"], a["correction"])
            self.assertEqual(len(b["correction"]), 600)
            self.assertEqual(a["after"]["status"], "unresolved")
            self.assertEqual(b["saved"]["status"], "exceeds")
            self.assertEqual(b["after"]["status"], "below")
            self.assertLess(b["after"]["upper"], LIMIT * ATTO)
            self.assertLessEqual(b["after"]["upper"], 87495173)
            overlap(b["coarse"], b["after"])
            for desc in [*b["refinement"], b["coarse"], b["after"]]:
                self.assertEqual(desc["history_upper"], a["after"]["history_upper"])
            self.assertLessEqual(b["factor_ppb"], 584290157)
            self.assertLessEqual(b["corrected_error_upper"], 978984)
            self.assertLess(b["corrected_error_upper"], b["initial_error_range"][0])
            self.assertLess(b["change_upper"] + b["corrected_error_upper"], 10**9)
            old = load(output(840))["sides"][side]
            self.assertTrue(np.all(np.array(b["outgoing"], object) >= old["outgoing"]))

    def test_wrong_seed(self):
        with self.assertRaises(ValueError):
            refinement(842)
