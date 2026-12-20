"""Recheck the strict endpoint and the next incoming term independently."""

import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-12-contact-trace"),
    str(HERE.parent / "2026-12-16-convergence"),
]

import direction_balance as db
from feedback_857 import PAIRS, merge, records, verified
from slip_space import chain_to, interval


def before_clipping(step, side):
    """Sum the previous frame bounds with the same certified load history."""
    from fractions import Fraction

    import chain_balance as c
    import numpy as np
    from chain_bounds import history_ratio, up
    from refine_856 import B

    path, _, _, _, _ = records(step)
    pre = json.loads(path.read_bytes())
    info = pre["sides"][side]
    f = info["factors_ppb"]
    weights = [max(f[:2]), *f[2:]]
    hist = chain_to(step - 1)[0]
    proof = verified(pre, step)[side]["feedback"]
    terms = {row["step"]: row for row in proof["terms"]}
    total = np.zeros(25, object)
    old = total.copy()
    for j, rate in enumerate(weights, 831):
        row = np.array(hist[j]["sides"][side]["outgoing"], object)
        if j in terms:
            term = terms[j]
            total += term.get("previous_scaled", term["scaled"])
        else:
            total += rate * (row - old)
        old = row
    a, d = c.integers(c.geometry().load)
    return history_ratio(up(total, B), Fraction(a @ a, d * d))


class Contact(unittest.TestCase):
    def test_sum_before_clipping(self):
        for side, old, new in (
            ("plus", 90248829, 81174916),
            ("minus", 90254233, 81179846),
        ):
            self.assertEqual(before_clipping(874, side), old)
            path = records(874)[0]
            self.assertEqual(
                verified(json.loads(path.read_bytes()), 874)[side]["history_upper"], new
            )
            self.assertLess(new, old)

    def test_strict_force(self):
        hist, _ = chain_to(873)
        self.assertEqual(hist[873]["prior"], chain_to(872)[1])
        for side, upper in (("plus", 98747731), ("minus", 98751706)):
            s = hist[873]["sides"][side]
            self.assertEqual(s["after"]["upper"], upper)
            self.assertLess(s["factor_ppb"], 10**9)
            self.assertLessEqual(s["change_upper"] + s["corrected_error_upper"], 10**9)
        with self.assertRaises(ValueError):
            chain_to(max(db.FIXED_FILES) + 1)

    def test_slip(self):
        report = json.loads((HERE / "slip.json").read_bytes())
        self.assertEqual(report["chain"], chain_to(873)[1])
        for groups in report["sides"].values():
            self.assertEqual(set(groups), {"4", "5", "6", "p8"})
            for group in groups.values():
                self.assertEqual(group["source"]["chain"], report["chain"])
                self.assertEqual(
                    [v["step"] for v in group["endpoints"]], list(range(858, 874))
                )
                for row in group["endpoints"]:
                    self.assertEqual(interval(*row["squares"]), row["field"])
                    self.assertEqual(interval(*row["signed_squares"]), row["signed"])
        self.assertGreater(
            report["sides"]["minus"]["p8"]["endpoints"][6]["field"]["lower_ppb"], 10**6
        )

    def test_tighter_history_without_claiming_endpoint(self):
        path, _, prior, file, _ = records(874)
        pre = json.loads(path.read_bytes())
        self.assertEqual(prior, chain_to(873)[1])
        for row in verified(pre, 874).values():
            self.assertNotIn("after", row)
            self.assertLess(row["history_upper"], 10**8)
            terms = [part for part in row["feedback"]["terms"] if part["step"] >= 861]
            self.assertEqual(len(terms), 13)
            for item in terms:
                self.assertLess(sum(item["scaled"]), sum(item["previous_scaled"]))
                self.assertLess(item["factor_ppb"], 10**9)
        bad = json.loads(file.read_bytes())
        bad["plus"]["terms"][-1]["scaled"][0] += 1
        with self.assertRaises(ValueError):
            merge(pre, bad, 874)
        with self.assertRaises(ValueError):
            records(max(PAIRS) + 1)
