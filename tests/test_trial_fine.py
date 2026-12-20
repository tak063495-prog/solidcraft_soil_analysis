"""Reject missing loads, inconsistent pressure rules, or broken history links."""

import unittest

from scripts import trial_corrections as correction
from scripts import trial_cycle as cycle
from scripts import trial_validation as view


class RefinementTests(unittest.TestCase):
    def test_dense_point_count_and_reference(self):
        fine = {
            "5" + s: view.evidence("fine-" + s + ".json") for s in ("plus", "minus")
        }
        coarse = view.evidence("mixed.json")
        base = view.evidence("cycles.json")
        cycle.fine_cycles(fine, base, coarse)
        row = fine["5minus"]["rows"][1047]
        row[4] -= 1
        with self.assertRaises(ValueError):
            cycle.fine_cycles(fine, base, coarse)
        row[4] += 1
        fine["5minus"]["reference"] = base["5plus"]["reference"]
        with self.assertRaises(ValueError):
            cycle.fine_cycles(fine, base, coarse)

    def test_opening_replay(self):
        fine = {
            "5" + s: view.evidence("fine-" + s + ".json") for s in ("plus", "minus")
        }
        data = {s: view.evidence("opening-" + s + ".json") for s in ("plus", "minus")}
        cycle.opening(data, fine)
        for side, item in data.items():
            self.assertEqual(829 + item["delta"].index(max(item["delta"])), 1048)
            self.assertLess(max(item["delta"]), max(fine["5" + side]["delta"]))
        data["plus"]["rows"][0][3] = 1e-10
        with self.assertRaises(ValueError):
            cycle.opening(data, fine)

    def test_next_mandatory_load(self):
        merged = view.evidence("bisection.json")
        latest = view.evidence("turns.json")
        for key in ("paths", "shared"):
            merged[key]["deep"] = latest[key]["deep"]
        base = view.evidence("local.json")
        cycle.bisection(merged, base, view.history, extended=True)
        merged["shared"]["deep"]["rows"].pop()
        with self.assertRaises(ValueError):
            cycle.bisection(merged, base, view.history, extended=True)

    def test_integer_chain_and_slip(self):
        self.assertEqual(correction.audit(view.FILES["fixed-878.json"], end=878), 25200)
        proof = view.evidence("fixed-878.json")
        slip = view.evidence("slip878.json")
        old = {"strict_end": 869}
        view.continuous(proof, slip, old, end=878)
        with self.assertRaises(ValueError):
            view.continuous(proof, view.evidence("slip877.json"), old, end=878)
        with self.assertRaises(ValueError):
            view.incoming(view.evidence("feedback-878.json"), 876)


if __name__ == "__main__":
    unittest.main()
