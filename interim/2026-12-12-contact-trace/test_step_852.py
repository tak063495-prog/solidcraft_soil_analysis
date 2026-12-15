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
    def test_replay_metadata(self):
        from copy import deepcopy

        import direction_balance as db
        import fast_chain

        self.assertEqual(db.RAW_852, RAW)
        self.assertNotEqual(db.REFINED_852, output(852))
        seed = db.refinement(852)
        empty = {**seed, "sides": {}}
        updated = db.selective_report(seed, empty, fast_chain.EXECUTOR)
        self.assertEqual(updated["reference"], RAW)
        self.assertEqual(updated["executor"], fast_chain.EXECUTOR)
        self.assertEqual(updated["source"], fast_chain.REFERENCE)
        self.assertEqual(updated["additional_integration"], "two_thirds_per_visit")
        self.assertEqual(seed, load(output(852)))
        bad = deepcopy(seed)
        bad["sides"]["minus"]["after"]["status"] = "below"
        for a, b, c in (
            (seed, empty, fast_chain.REFERENCE),
            (seed, {**empty, "prior": "changed"}, fast_chain.EXECUTOR),
            (bad, empty, fast_chain.EXECUTOR),
            ({**seed, "sides": {}}, empty, fast_chain.EXECUTOR),
        ):
            with self.assertRaisesRegex(ValueError, "different selective baseline"):
                db.selective_report(a, b, c)

    def test_replay_wiring(self):
        import tempfile
        from pathlib import Path
        from types import SimpleNamespace
        from unittest.mock import patch

        import direction_balance as db
        import fast_chain

        seed = db.refinement(852)

        def setup(g, side, parent, step, previous, layout):
            self.assertEqual(step, 852)
            old = previous[851]["sides"][side]
            return (
                old["record"],
                None,
                np.asarray(old["outgoing"], object),
                None,
                None,
                None,
            )

        def run_stub(*args, **kwargs):
            s = kwargs["seed"]
            self.assertIn(s, seed["sides"].values())
            self.assertTrue(kwargs["reintegrate"])
            self.assertFalse(kwargs["accelerate"])
            self.assertFalse(kwargs["resume_fine"])
            self.assertEqual(kwargs["corrections"], 0)
            self.assertIsNone(kwargs["update_depths"])
            self.assertIsNotNone(kwargs["center_bound"])
            for label in (
                "separate_loads",
                "mixed_force",
                "fine_projection",
                "patch_loads",
                "gram_loads",
            ):
                self.assertTrue(kwargs[label])
            self.assertEqual(args[6][2].tolist(), s["incoming"])
            self.assertEqual(args[7], (10, 11, 13))
            return {**s, "outgoing": s["incoming"]}

        with (
            tempfile.TemporaryDirectory() as temp,
            patch.object(
                db.fast_chain, "build_fast", return_value=(None, fast_chain.EXECUTOR)
            ),
            patch.object(db, "start", side_effect=setup),
            patch.object(db, "compliance", return_value=()),
            patch.object(db, "Response", return_value=SimpleNamespace(verified=None)),
            patch.object(db, "jumps", return_value=None),
            patch.object(db, "paired_response", return_value=None),
            patch.object(db, "solve", side_effect=run_stub) as mocked,
            patch("builtins.print"),
        ):
            report = db.run(None, Path(temp) / "stop", 852, refine=True, workers=7)
        self.assertEqual(mocked.call_count, 2)
        self.assertEqual(report["reference"], RAW)
        self.assertEqual(set(report["sides"]), {"plus", "minus"})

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
