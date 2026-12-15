"""Step 846, retaining the first uncertain result for both histories."""

import unittest
from fractions import Fraction

import numpy as np
from chain_balance import (
    ATTO,
    LIMIT,
    digest,
    geometry,
    integers,
    load,
    output,
    overlap,
    solve,
)
from chain_bounds import history_ratio
from direction_balance import (
    PROJECTED,
    RAW_846,
    REFINED_846,
    REFINED_846_HASH,
    attenuate,
    certificate,
    prior_files,
    refinement,
)


class Step846(unittest.TestCase):
    def test_unchanged_seed(self):
        report = refinement(846)
        self.assertEqual(digest(output(846)), RAW_846)
        self.assertNotEqual(output(846), REFINED_846)
        self.assertNotIn(846, prior_files(846))
        self.assertEqual(report["prior"], digest(output(845)))
        self.assertEqual(report["direction"], PROJECTED)
        self.assertEqual(report["step"], 846)
        self.assertEqual(report["patch_area"], "occupied_products")
        self.assertEqual(report["initial_loads"], "paired_ball")
        self.assertEqual(report["source"], load(output(845))["source"])
        f, q = integers(geometry().load)
        scale = Fraction(f @ f, q * q)
        for side, cert in certificate(846).items():
            with self.subTest(side=side):
                r = report["sides"][side]
                old = load(output(845))["sides"][side]
                self.assertEqual(r["record"], cert["record"])
                self.assertEqual(r["possible_cells"], 17005)
                total = np.array(old["outgoing"], object)
                carry = attenuate(total, cert["rate_ppb"])
                self.assertEqual(r["incoming"], carry.tolist())
                self.assertEqual(r["saved"]["history_upper"], 0)
                for k in ("saved", "before"):
                    self.assertEqual(r[k]["status"], "exceeds")
                    self.assertGreater(r[k]["lower"], ATTO * LIMIT)
                self.assertEqual([v["depth"] for v in r["refinement"]], [11, 11, 12])
                for d in [
                    r["before"],
                    r["intermediate"],
                    r["second"],
                    *r["refinement"],
                    r["coarse"],
                    r["after"],
                ]:
                    self.assertEqual(d["history_upper"], history_ratio(carry, scale))
                overlap(r["coarse"], r["after"])
                a = r["after"]
                self.assertEqual((a["depth"], a["last"]), (13, 18))
                self.assertEqual(a["status"], "unresolved")
                self.assertLess(a["lower"], ATTO * LIMIT)
                self.assertGreater(a["upper"], ATTO * LIMIT)
                self.assertEqual(a["upper"], 106595416 if side == "plus" else 106598379)
                self.assertEqual(
                    a["center_floor"] + 1 + a["radius_upper"] + a["history_upper"],
                    a["upper"],
                )
                self.assertTrue(0 < r["factor_ppb"] < 10**9)
                self.assertLess(r["change_upper"] + r["corrected_error_upper"], 10**9)
                self.check_loads(r, total)

    def test_refined(self):
        original = refinement(846)
        self.assertEqual(digest(REFINED_846), REFINED_846_HASH)
        result = load(REFINED_846)
        self.assertEqual(result["reference"], RAW_846)
        for k, v in original.items():
            if k != "sides":
                self.assertEqual(result[k], v)
        for side, x in original["sides"].items():
            with self.subTest(side=side):
                r = result["sides"][side]
                for k in (
                    "record",
                    "incoming",
                    "saved",
                    "before",
                    "intermediate",
                    "second",
                ):
                    self.assertEqual(r[k], x[k])
                self.assertEqual(r["refinement"], x["refinement"] + [x["after"]])
                self.assertNotEqual(r["correction"], x["correction"])
                overlap(r["coarse"], r["after"])
                self.assertEqual(r["after"]["status"], "below")
                self.assertEqual(
                    r["after"]["upper"], 87475925 if side == "plus" else 87479404
                )
                self.assertLess(r["after"]["upper"], ATTO * LIMIT)
                self.check_loads(
                    r, np.array(load(output(845))["sides"][side]["outgoing"], object)
                )

    def check_loads(self, row, total):
        terms = row["load_bounds"]
        old, center, paired = [
            np.array(terms[k], object) for k in ("displacement", "center", "paired")
        ]
        for bound in (old, center, paired):
            self.assertEqual(bound.shape, (25,))
            self.assertTrue(np.all(bound >= 0))
        self.assertTrue(np.all(center + paired < old))
        extra = np.array(row["outgoing"], object) - total
        self.assertTrue(np.all(extra >= 1 + center + paired))

    def test_invalid_fine_update(self):
        for seed, n, d in ((None, 1, None), ({}, 0, None), ({}, 2, None), ({}, 1, 12)):
            with self.assertRaisesRegex(ValueError, "single update"):
                solve(
                    *([None] * 8),
                    resume_fine=True,
                    seed=seed,
                    corrections=n,
                    final_update_depth=d,
                )
        with self.assertRaises(ValueError):
            refinement(845)
