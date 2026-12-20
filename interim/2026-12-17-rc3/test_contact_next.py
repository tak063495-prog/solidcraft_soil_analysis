"""Regression of certified C-02 endpoint, slip and history-only follow-up."""

import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-12-contact-trace"),
    str(HERE.parent / "2026-12-16-convergence"),
]

import confirm
import direction_balance as db
from feedback_857 import PAIRS, records, verified
from slip_space import chain_to, interval


class Contact(unittest.TestCase):
    def test_contact_box(self):
        actual = confirm.run()
        self.assertEqual(actual, json.loads((HERE / "response.json").read_bytes()))
        hist, head = chain_to(872)
        self.assertEqual(head, actual["head"])
        for side, upper in (("plus", 92942437), ("minus", 92948781)):
            q = actual[side]
            self.assertLess(q["factor_ppb"], 10**9)
            self.assertLess(q["error_atto"], q["original_error_atto"])
            self.assertLessEqual(q["error_atto"] + q["change_atto"], 10**9)
            self.assertEqual(hist[872]["sides"][side]["after"]["upper"], upper)
        with self.assertRaises(ValueError):
            chain_to(max(db.FIXED_FILES) + 1)

    def test_slip(self):
        slip = json.loads((HERE / "slip.json").read_bytes())
        self.assertEqual(slip["chain"], chain_to(872)[1])
        for groups in slip["sides"].values():
            for group in groups.values():
                self.assertEqual(group["source"]["chain"], slip["chain"])
                self.assertEqual(
                    [r["step"] for r in group["endpoints"]], list(range(858, 873))
                )
                for item in group["endpoints"]:
                    self.assertEqual(interval(*item["squares"]), item["field"])
                    self.assertEqual(interval(*item["signed_squares"]), item["signed"])
        self.assertGreater(
            slip["sides"]["minus"]["p8"]["endpoints"][6]["field"]["lower_ppb"], 10**6
        )

    def test_feedback(self):
        path, _, prior, _, _ = records(873)
        self.assertEqual(chain_to(872)[1], prior)
        for item in verified(json.loads(path.read_bytes()), 873).values():
            self.assertNotIn("after", item)
            self.assertLess(item["history_upper"], 10**8)
            parts = [r for r in item["feedback"]["terms"] if r["step"] >= 861]
            self.assertEqual(len(parts), 12)
            for term in parts:
                self.assertLess(term["factor_ppb"], 10**9)
                for selected, previous, trial in zip(
                    term["scaled"],
                    term["previous_scaled"],
                    term["candidate_scaled"],
                    strict=True,
                ):
                    self.assertEqual(selected, min(previous, trial))
        with self.assertRaises(ValueError):
            records(max(PAIRS) + 1)
