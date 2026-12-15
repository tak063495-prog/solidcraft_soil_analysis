"""Step 852's first signed intervals stay separate from any later integration."""

import unittest
from fractions import Fraction

import numpy as np
import test_continuation
from chain_balance import ATTO, LIMIT, digest, geometry, integers, load, output, overlap
from chain_bounds import history_ratio
from direction_balance import ANGULAR, PROJECTED, attenuate, certificate, prior_files
from fast_chain import REFERENCE

RAW = "4ebf8a28338525e05fbdf4496c88a9acebc19e42f69abb7c8b4ff673ff86ea0c"


class Step852(unittest.TestCase):
    def test_fixed_initial_record(self):
        report = load(output(852))
        self.assertEqual(digest(output(852)), RAW)
        self.assertEqual(report["prior"], digest(output(851)))
        self.assertNotIn(852, prior_files(852))
        self.assertEqual(report["source"], REFERENCE)
        self.assertEqual(report["direction"], PROJECTED)
        self.assertEqual(report["angular"], ANGULAR)
        self.assertEqual(report["step"], 852)
        self.assertEqual(report["units"], ATTO)
        self.assertEqual(report["residual_bound"], "paired_cross_terms")
        self.assertEqual(report["quadrature_response"], "split_paired_loads")
        self.assertEqual(report["final_projection_depths"], [4, 5])
        self.assertNotIn("executor", report)
        self.assertNotIn("reference", report)
        self.assertEqual(set(report["sides"]), {"plus", "minus"})
        f, q = integers(geometry().load)
        scale = Fraction(f @ f, q * q)
        prior = load(output(851))
        for side, proof in certificate(852).items():
            with self.subTest(side=side):
                r = report["sides"][side]
                old = prior["sides"][side]
                self.assertEqual(r["record"], proof["record"])
                self.assertEqual(r["record"], old["record"])
                self.assertEqual(r["possible_cells"], 25564)
                total = np.asarray(old["outgoing"], object)
                carried = attenuate(total, proof["rate_ppb"])
                self.assertEqual(r["incoming"], carried.tolist())
                self.assertTrue(np.all(r["outgoing"] >= total))
                self.assertEqual(len(r["correction"]), 600)
                self.assertEqual(len(r["mix_weights"]), 8)
                self.assertEqual(
                    [e["depth"] for e in r["refinement"]], [11, 11, 11, 12, 13]
                )
                self.assertEqual(r["saved"]["history_upper"], 0)
                self.assertEqual(r["before"]["status"], "exceeds")
                self.assertEqual(r["saved"]["status"], "exceeds")
                check = test_continuation.Continuation().check_interval
                check(r["saved"])
                a = r["after"]
                for j in (
                    r["before"],
                    r["intermediate"],
                    r["second"],
                    *r["refinement"],
                    r["coarse"],
                    a,
                ):
                    check(j)
                    self.assertEqual(j["history_upper"], history_ratio(carried, scale))
                overlap(r["coarse"], a)
                self.assertEqual(
                    (a["depth"], a["last"], a["visits"]), (13, 18, 42266178)
                )
                self.assertEqual(a["radius_upper"], 41230747)
                self.assertEqual(a["status"], "unresolved")
                self.assertEqual(a["lower"], 0)
                self.assertGreater(a["upper"], ATTO * LIMIT)
                self.assertEqual(
                    (a["sum_upper"], a["patch_mixed_upper"], a["mixed_upper"]),
                    (107081864, 106236245, 105645479)
                    if side == "plus"
                    else (107086613, 106240949, 105650164),
                )
                self.assertEqual(a["upper"], a["mixed_upper"])
                self.assertTrue(0 < r["factor_ppb"] < 10**9)
                self.assertLess(r["change_upper"] + r["corrected_error_upper"], 10**9)
                bounds = r["load_bounds"]
                self.assertEqual(
                    bounds["center"],
                    list(
                        map(min, bounds["unsigned_center"], bounds["projected_center"])
                    ),
                )
                self.assertEqual(
                    bounds["paired"],
                    list(
                        map(
                            min,
                            bounds["paired_ball"],
                            bounds["paired_projected"],
                            bounds["paired_split"],
                        )
                    ),
                )
