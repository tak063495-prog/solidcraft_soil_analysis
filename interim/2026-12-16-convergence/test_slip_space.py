"""Check both signed integrals and fields against the corrected path."""

import unittest

import numpy as np
import slip_space as space


class SlipSpaceTest(unittest.TestCase):
    def test_steps_and_thresholds(self):
        history, head = space.chain_to(856)
        self.assertEqual(head, space.db.REFINED_856_HASH)
        for side, p8 in (("plus", (20, 20)), ("minus", (18, 19))):
            rows = space.chain.load(space.HERE / f"cert{side}.json")
            self.assertEqual(set(rows), {"4", "5", "6", "p8"})
            for k, r in rows.items():
                self.assertEqual(r["source"]["chain"], head)
                self.assertEqual(
                    r["source"]["base"], history[856]["sides"][side]["record"]
                )
                steps = r["steps"]
                self.assertEqual([x["step"] for x in steps], list(range(830, 857)))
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
                self.assertEqual(tuple(counts), p8 if k == "p8" else (27, 27))
            self.assertEqual(rows["6"]["source"]["stored"], rows["6"]["source"]["base"])

    def test_no_underflow_or_overflow(self):
        with self.assertRaises(ValueError):
            space.interval(0, 0, 0, 1)
        with self.assertRaises(ValueError):
            space.chain_to(857)
        for f in (space.step, space.active):
            coeff = np.full((1, 2, 3, 15), 2**29 - 100, np.int64)
            with self.assertRaises(ValueError):
                f(coeff, 100)
            with self.assertRaises(ValueError):
                f(coeff // 2, 129)
        with self.assertRaises(ValueError):
            space.narrow(np.zeros((2, 2, 3, 15), np.int64), 8)

    def test_inclusive_boundary(self):
        self.assertEqual(space.interval(1, 1, 10**6, 10**6)["status"], "below")
        self.assertEqual(space.interval(1, 2, 10**6, 10**6)["status"], "unresolved")
        self.assertEqual(space.interval(2, 2, 10**6, 10**6)["status"], "exceeds")
