"""Keep archived force balance checks separate from prescribed displacement tests."""

import unittest

from scripts import trial_response as response
from scripts.trial_validation import evidence


class Partitions(unittest.TestCase):
    def setUp(self):
        self.items = {key: evidence(f"local-{key}.json") for key in ("deep", "baseA")}
        self.paths = evidence("turns.json")["paths"]

    def check(self):
        return response.partitions(self.items, self.paths)

    def test_rows(self):
        report = self.check()
        self.assertEqual(sum(len(doc["rows"]) for doc in report.values()), 192)
        self.assertGreater(report["baseA"]["rows"][-1]["samples"][-1][0], 0.03)
        self.assertLess(report["deep"]["corrected"][-1]["previous_mm"], 0.0061)

    def test_dropped_path(self):
        self.items["deep"]["rows"].pop(14)
        with self.assertRaises(ValueError):
            self.check()

    def test_missing_subdivision(self):
        self.items["deep"]["corrected"].pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_failed_endpoint(self):
        self.items["deep"]["corrected"][1]["gap"] = 1e-9
        with self.assertRaises(ValueError):
            self.check()

    def test_invalid_reference(self):
        self.items["baseA"]["rows"][0]["samples"][0][0] = 1e-8
        with self.assertRaises(ValueError):
            self.check()

    def test_wrong_load(self):
        self.items["deep"]["rows"][45]["load"] += 0.00001
        with self.assertRaises(ValueError):
            self.check()
