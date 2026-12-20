"""Make the limitations of the displacement comparison explicit in the trial."""

import unittest

from scripts import trial_response
from scripts.trial_validation import evidence


class Directional(unittest.TestCase):
    def setUp(self):
        self.paths = evidence("turns.json")["paths"]
        self.items = {
            name: evidence(f"directional-{name}.json") for name in ("deep", "baseA")
        }

    def check(self):
        return trial_response.directional(self.items, self.paths)

    def test_reversal_and_origin(self):
        for name, count, first in [("baseA", 61, 8), ("deep", 109, 15)]:
            item = self.check()[name]
            hits = [r for r in item["rows"][1:] if max(r["ratios"][2][:3]) < -1.0e-6]
            self.assertEqual(len(hits), count)
            self.assertEqual(hits[0]["step"], first)
            self.assertGreater(min(row["ratios"][2][3] for row in hits), 0.99)
            self.assertLess(item["maximum_difference"], 6.0e-9)
            # The direction selected at the end of one path need not
            # have negative incremental work at the end of the other.
            self.assertGreater(item["rows"][-1]["ratios"][int(name == "baseA")][1], 0.1)

    def test_missing_probe(self):
        self.items["deep"]["rows"][124]["ratios"].pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_load_sequence(self):
        self.items["deep"]["rows"][15]["load"] += 1.0e-6
        with self.assertRaises(ValueError):
            self.check()

    def test_external_work(self):
        self.items["baseA"]["rows"][-1]["body"] = 1.0e-10
        with self.assertRaises(ValueError):
            self.check()

    def test_nonfinite(self):
        self.items["deep"]["rows"][16]["ratios"][1][1] = float("nan")
        with self.assertRaises(ValueError):
            self.check()

    def test_unverified_history(self):
        self.items["baseA"]["rust"]["relative_free_residual"] = 1.0e-7
        with self.assertRaises(ValueError):
            self.check()

    def test_fixed_probe_changes(self):
        self.items["baseA"]["directions"]["baseA"]["sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            self.check()


class Midpoint(unittest.TestCase):
    def setUp(self):
        self.path = evidence("turns.json")["paths"]["baseA"]
        self.item = evidence("passed.json")

    def check(self):
        return trial_response.midpoint(self.item, self.path)

    def test_same_load_comparison(self):
        data = self.check()
        self.assertEqual(len(data["history"]), 69)
        self.assertEqual(len(data["changes"]), 13)
        self.assertEqual(data["changes"][-1][:2], [68, 1.0])
        self.assertAlmostEqual(data["changes"][-1][2], 0.066514074, 8)

    def test_different_initial_path(self):
        self.item["history"][54][0] -= 0.0001
        with self.assertRaises(ValueError):
            self.check()

    def test_wrong_midpoint(self):
        self.item["history"][55][0] += 0.0001
        with self.assertRaises(ValueError):
            self.check()

    def test_skipped_load(self):
        self.item["changes"].pop(4)
        with self.assertRaises(ValueError):
            self.check()
