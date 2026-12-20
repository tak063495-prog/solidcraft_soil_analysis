"""Verify interval records independently of the browser display."""

import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import direction_balance as db
from feedback_857 import PAIRS, records, verified
from slip_space import chain_to, interval


class Contact(unittest.TestCase):
    def test_force_and_slip(self):
        hist, head = chain_to(871)
        self.assertEqual(hist[871]["prior"], chain_to(870)[1])
        slip = json.loads((HERE / "slip.json").read_bytes())
        self.assertEqual(head, slip["chain"])
        for side, upper in (("plus", 82942049), ("minus", 82945683)):
            row = hist[871]["sides"][side]
            self.assertEqual(row["after"]["upper"], upper)
            self.assertLess(row["factor_ppb"], 10**9)
            self.assertEqual(len(row["correction"]), 600)
            self.assertEqual(
                row["after"]["history_upper"], row["transport"]["history_upper"]
            )
            for group in slip["sides"][side].values():
                self.assertEqual(group["source"]["chain"], head)
                self.assertEqual(
                    [r["step"] for r in group["endpoints"]], list(range(858, 872))
                )
                for item in group["endpoints"]:
                    self.assertEqual(interval(*item["squares"]), item["field"])
                    self.assertEqual(interval(*item["signed_squares"]), item["signed"])
            warning = slip["sides"]["minus"]["p8"]["endpoints"][6]["field"]
            self.assertGreater(warning["lower_ppb"], 1000000)

    def test_incoming_is_not_an_endpoint(self):
        path, _, prev, _, _ = records(872)
        self.assertEqual(chain_to(871)[1], prev)
        for side, item in verified(json.loads(path.read_bytes()), 872).items():
            self.assertLess(item["history_upper"], 10**8)
            self.assertNotIn("after", item)
            for j in (872, 873, 874, 875, 880, 890):
                p = json.loads((HERE / f"preflight-{j}-{side}.json").read_bytes())
                self.assertEqual(
                    (p["side"], p["step"], p["record"]), (side, j, item["record"])
                )
                self.assertLessEqual(p["signed_lower_ppb"], p["signed_upper_ppb"])
        with self.assertRaises(ValueError):
            chain_to(max(db.FIXED_FILES) + 1)
        with self.assertRaises(ValueError):
            records(max(PAIRS) + 1)
