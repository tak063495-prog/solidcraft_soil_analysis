"""Reject missing increments, swapped references and non-converged records."""

import unittest

from scripts import trial_cycle as check
from scripts import trial_validation as trial


class TestCycle(unittest.TestCase):
    def test_endpoints(self):
        data = check.cycles(trial.evidence("cycles.json"))
        mixed = check.mixed(trial.evidence("mixed.json"), data)
        for side in ("plus", "minus"):
            key = "4" + side
            before = data[key]
            self.assertEqual(len(mixed[key]["rows"]), 4156)
            self.assertEqual(len(data["5" + side]["rows"]), 196)
            self.assertEqual(before["rows"][3603][4], 18296)
            self.assertGreater(before["gap_m"][3603], 4.4e-8)
            rows = check.normal(
                trial.evidence("normal-" + side + ".json"), side, before
            )
            self.assertLess(max(row[3] for row in rows), 3e-12)
            self.assertLess(rows[60][3], 5e-13)

    def test_reject_invalid_status(self):
        data = trial.evidence("cycles.json")
        for key, j, k, value in [
            ("4minus", 512, 1, 0),
            ("4plus", 1041, 4, 1),
            ("4plus", 100, 7, 0),
            ("4minus", 4155, 3, 1e-10),
            ("5plus", 1, 4, float("nan")),
            ("5minus", 1, 3, 1),
        ]:
            row = data[key]["rows"][j]
            prev = row[k]
            row[k] = value
            with self.assertRaises(ValueError):
                check.cycles(data)
            row[k] = prev
        data["4minus"]["rows"].pop()
        with self.assertRaises(ValueError):
            check.cycles(data)

    def test_same_source(self):
        data = trial.evidence("cycles.json")
        mixed = trial.evidence("mixed.json")
        mixed["4plus"]["reference"] = data["4minus"]["reference"]
        with self.assertRaises(ValueError):
            check.mixed(mixed, data)
        normal = trial.evidence("normal-plus.json")
        normal["rows"][60][3] = 0.1
        with self.assertRaises(ValueError):
            check.normal(normal, "plus", data["4plus"])

    def test_slope(self):
        old = trial.evidence("local.json")
        data = check.bisection(trial.evidence("bisection.json"), old, trial.history)
        self.assertEqual(len(data["shared"]["seek"]["rows"]), 54)
        self.assertLess(data["paths"]["seek"]["rust"]["progress"], 1.0)
        data["shared"]["seek"]["rows"][-1]["load"] = 1.0
        with self.assertRaises(ValueError):
            check.bisection(data, old, trial.history)
