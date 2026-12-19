"""Independently check the 874 force certificate and incoming 875 history."""

import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-12-contact-trace"),
    str(HERE.parent / "2026-12-16-convergence"),
    str(HERE.parent / "2026-12-20-rc4"),
]
import direction_balance as db
from feedback_857 import PAIRS, merge, records, verified
from slip_space import chain_to, interval
from test_forward import before_clipping


class Strict(unittest.TestCase):
    def test_complete_prefix_and_tampering(self):
        final = max(db.FIXED_FILES)
        self.assertEqual(sorted(db.FIXED_FILES), list(range(858, final + 1)))
        self.assertEqual(sorted(PAIRS), list(range(858, max(PAIRS) + 1)))
        for step in PAIRS:
            path, digest, prior, file, pin = records(step)
            self.assertEqual((db.digest(path), db.digest(file)), (digest, pin))
            self.assertEqual(json.loads(path.read_bytes())["prior"], prior)
        with (
            patch.dict(db.FIXED_FILES, {864: (db.FIXED_864, "0" * 64)}),
            self.assertRaisesRegex(ValueError, "864"),
        ):
            db.prior_files(875)
        with self.assertRaises(ValueError):
            db.fixed_prefix(final + 2)

    def test_874_equilibrium(self):
        hist, head = chain_to(874)
        self.assertEqual(head, db.FIXED_874_HASH)
        self.assertEqual(hist[874]["prior"], chain_to(873)[1])
        for key, expected in (("plus", 97308331), ("minus", 97311389)):
            info = hist[874]["sides"][key]
            self.assertEqual(info["after"]["upper"], expected)
            self.assertLess(expected, 10**8)
            self.assertLess(info["factor_ppb"], 10**9)
            self.assertLessEqual(
                info["change_upper"] + info["corrected_error_upper"], 10**9
            )

    def test_slip(self):
        report = json.loads((HERE / "slip.json").read_bytes())
        self.assertEqual(report["chain"], chain_to(874)[1])
        self.assertEqual(len(report["failures"]), 1)
        for groups in report["sides"].values():
            self.assertEqual(set(groups), {"4", "5", "6", "p8"})
            for group in groups.values():
                self.assertEqual(group["source"]["chain"], report["chain"])
                self.assertEqual(
                    [r["step"] for r in group["endpoints"]], list(range(858, 875))
                )
                for row in group["endpoints"]:
                    self.assertEqual(interval(*row["squares"]), row["field"])
                    self.assertEqual(interval(*row["signed_squares"]), row["signed"])
            self.assertEqual(groups["5"]["endpoints"][-1]["field"]["upper_ppb"], 16129)
        self.assertGreater(
            report["sides"]["minus"]["p8"]["endpoints"][6]["field"]["lower_ppb"], 10**6
        )

    def test_875_history_only(self):
        path, _, prior, file, _ = records(875)
        self.assertEqual(prior, chain_to(874)[1])
        pre = json.loads(path.read_bytes())
        data = verified(pre, 875)
        for key, old, new in (
            ("plus", 98000831, 85901890),
            ("minus", 98006604, 85907042),
        ):
            row = data[key]
            self.assertNotIn("after", row)
            self.assertEqual(row["history_upper"], new)
            self.assertEqual(before_clipping(875, key), old)
            self.assertLess(new, old)
            terms = [t for t in row["feedback"]["terms"] if t["step"] >= 861]
            self.assertEqual([t["step"] for t in terms], list(range(861, 875)))
            for term in terms:
                self.assertLess(sum(term["scaled"]), sum(term["previous_scaled"]))
                self.assertLess(term["factor_ppb"], 10**9)
        bad = json.loads(file.read_bytes())
        bad["minus"]["terms"][-1]["scaled"][0] += 1
        with self.assertRaises(ValueError):
            merge(pre, bad, 875)
