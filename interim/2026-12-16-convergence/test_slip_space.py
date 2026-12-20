"""Check both signed integrals and fields against the corrected path."""

import unittest
from unittest.mock import patch

import numpy as np
import slip_space as space


class SlipSpaceTest(unittest.TestCase):
    def test_steps_and_thresholds(self):
        self.check_path(856, space.db.REFINED_856_HASH, space.HERE, (20, 20), (18, 19))

    def test_refined_steps(self):
        self.check_path(
            857,
            space.db.REFINED_857_HASH,
            space.HERE.parent / "2026-12-16-refinement" / "data",
            (21, 21),
            (19, 20),
        )

    def check_path(self, last, expected, folder, plus, minus):
        history, head = space.chain_to(last)
        self.assertEqual(head, expected)
        for side, p8 in (("plus", plus), ("minus", minus)):
            rows = space.chain.load(folder / f"cert{side}.json")
            self.assertEqual(set(rows), {"4", "5", "6", "p8"})
            for k, r in rows.items():
                self.assertEqual(r["source"]["chain"], head)
                self.assertEqual(
                    r["source"]["base"], history[last]["sides"][side]["record"]
                )
                steps = r["steps"]
                self.assertEqual([x["step"] for x in steps], list(range(830, last + 1)))
                counts = []
                for key, raw in (("field", "squares"), ("signed", "signed_squares")):
                    for x in steps:
                        self.assertEqual(space.interval(*x[raw]), x[key])
                        self.assertNotEqual(x[key]["status"], "unresolved")
                        if "coarse" in x:
                            old = x["coarse"]
                            self.assertEqual(old["depth"] + 1, x["depth"])
                            self.assertEqual(space.interval(*old[raw]), old[key])
                            self.assertLessEqual(
                                old[key]["lower_ppb"], x[key]["upper_ppb"]
                            )
                            self.assertLessEqual(
                                x[key]["lower_ppb"], old[key]["upper_ppb"]
                            )
                    counts.append(sum(x[key]["status"] == "below" for x in steps))
                self.assertEqual(
                    tuple(counts), p8 if k == "p8" else (last - 829, last - 829)
                )
            self.assertEqual(rows["6"]["source"]["stored"], rows["6"]["source"]["base"])

    def test_no_underflow_or_overflow(self):
        with self.assertRaises(ValueError):
            space.interval(0, 0, 0, 1)
        self.assertEqual(space.chain_to(858)[1], space.db.FIXED_858_HASH)
        self.assertEqual(space.chain_to(859)[1], space.db.FIXED_859_HASH)
        self.assertEqual(space.chain_to(860)[1], space.db.FIXED_860_HASH)
        self.assertEqual(space.chain_to(861)[1], space.db.FIXED_861_HASH)
        self.assertEqual(space.chain_to(862)[1], space.db.FIXED_862_HASH)
        self.assertEqual(space.chain_to(863)[1], space.db.FIXED_863_HASH)
        self.assertEqual(space.chain_to(864)[1], space.db.FIXED_864_HASH)
        self.assertEqual(space.chain_to(865)[1], space.db.FIXED_865_HASH)
        self.assertEqual(space.chain_to(866)[1], space.db.FIXED_866_HASH)
        self.assertEqual(space.chain_to(867)[1], space.db.FIXED_867_HASH)
        self.assertEqual(space.chain_to(868)[1], space.db.FIXED_868_HASH)
        self.assertEqual(space.chain_to(869)[1], space.db.FIXED_869_HASH)
        self.assertEqual(space.chain_to(870)[1], space.db.FIXED_870_HASH)
        self.assertEqual(space.chain_to(883)[1], space.db.FIXED_883_HASH)
        self.assertEqual(space.chain_to(882)[1], space.db.FIXED_882_HASH)
        self.assertEqual(space.chain_to(881)[1], space.db.FIXED_881_HASH)
        self.assertEqual(space.chain_to(880)[1], space.db.FIXED_880_HASH)
        self.assertEqual(space.chain_to(879)[1], space.db.FIXED_879_HASH)
        self.assertEqual(space.chain_to(878)[1], space.db.FIXED_878_HASH)
        self.assertEqual(space.chain_to(877)[1], space.db.FIXED_877_HASH)
        self.assertEqual(space.chain_to(876)[1], space.db.FIXED_876_HASH)
        self.assertEqual(space.chain_to(875)[1], space.db.FIXED_875_HASH)
        self.assertEqual(space.chain_to(874)[1], space.db.FIXED_874_HASH)
        self.assertEqual(space.chain_to(873)[1], space.db.FIXED_873_HASH)
        self.assertEqual(space.chain_to(872)[1], space.db.FIXED_872_HASH)
        self.assertEqual(space.chain_to(871)[1], space.db.FIXED_871_HASH)
        with self.assertRaises(ValueError):
            space.chain_to(max(space.db.FIXED_FILES) + 1)
        for f in (space.step, space.active):
            coeff = np.full((1, 2, 3, 15), 2**29 - 100, np.int64)
            with self.assertRaises(ValueError):
                f(coeff, 100)
            with self.assertRaises(ValueError):
                f(coeff // 2, 129)
        with self.assertRaises(ValueError):
            space.narrow(np.zeros((2, 2, 3, 15), np.int64), 8)

    def test_slip_overrun_after_ambiguous_depth(self):
        def sample(depth, status, lower, upper):
            return {
                "depth": depth,
                "step": 869,
                "field": {"lower_ppb": 0, "upper_ppb": 10, "status": "below"},
                "signed": {"lower_ppb": lower, "upper_ppb": upper, "status": status},
            }

        coarse = sample(7, "unresolved", 900000, 1200000)
        middle = sample(8, "exceeds", 1020000, 1150000)
        fine = sample(10, "exceeds", 1030000, 1140000)
        with patch.object(space, "band", side_effect=[iter([middle]), iter([fine])]):
            result = space.refine(None, coarse)
        self.assertEqual(result["signed"]["status"], "exceeds")
        self.assertEqual(result["coarse"]["signed"]["status"], "exceeds")
        self.assertIs(result["coarse"]["coarse"], coarse)
        with (
            patch.object(space, "band", return_value=iter([sample(8, "below", 0, 20)])),
            self.assertRaises(ValueError),
        ):
            space.refine(None, coarse)

    def test_slip_depth_limit_preserves_uncertainty(self):
        row = {"step": 869, "depth": 12, "field": {"status": "unresolved"}}
        self.assertIs(space.refine(None, row), row)

    def test_inclusive_boundary(self):
        self.assertEqual(space.interval(1, 1, 10**6, 10**6)["status"], "below")
        self.assertEqual(space.interval(1, 2, 10**6, 10**6)["status"], "unresolved")
        self.assertEqual(space.interval(2, 2, 10**6, 10**6)["status"], "exceeds")
