"""Failure cases for the local slope response in the offline beta."""

import unittest

from scripts import trial_response as report
from scripts.trial_validation import evidence


class ResponseChecks(unittest.TestCase):
    def setUp(self):
        self.data = evidence("response.json")
        self.halves = evidence("halves.json")

    def verify(self):
        return report.perturbations(
            self.data, self.halves, evidence("roots.json"), evidence("turning.json")
        )

    def test_locally_distinct(self):
        result = self.verify()
        self.assertEqual(sum(row["tangent"] > 0 for row in result["roots"]), 2)
        self.assertGreater(result["min"], 0.012)
        self.assertLess(result["split"]["distance_mm"], 1e-6)

    def test_changed_history(self):
        self.halves["start"] -= 1e-6
        with self.assertRaises(ValueError):
            self.verify()

    def test_changed_force(self):
        self.data["rows"][2]["points"][4]["work"] *= 1.0001
        with self.assertRaises(ValueError):
            self.verify()

    def test_missing_pair(self):
        self.data["rows"][0]["points"].pop()
        with self.assertRaises(ValueError):
            self.verify()

    def test_incomplete_replay(self):
        self.halves["rows"][0]["rust"]["increments"] -= 1
        with self.assertRaises(ValueError):
            self.verify()

    def test_failed_residual(self):
        self.data["rows"][4]["points"][3]["residual"] = 1e-9
        with self.assertRaises(ValueError):
            self.verify()
