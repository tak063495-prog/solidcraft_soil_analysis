"""A comparison must not hide missing stages, mispaired counts or wrong signs."""

import unittest

from partial_view import GRID, HERE, PAGE, compare, inspect, payload, read, render


class PartialViewTests(unittest.TestCase):
    def setUp(self):
        self.base = read(HERE / "partial-pair.json")["control"]
        self.weighted = read(HERE / "partial-12.json")
        self.trace = read(HERE / "partial-origins.json")

    def check_failure(self, message):
        with self.assertRaisesRegex(ValueError, message):
            compare(self.trace, self.base, self.weighted)

    def test_reject_unmatched_histories(self):
        self.trace["input_sha256"].reverse()
        self.check_failure("wrong origin input")

    def test_reject_wrong_counts(self):
        self.trace["accepted"]["512"][GRID + 48][2] = False
        self.check_failure("wrong accepted coordinates")

    def test_reject_wrong_placement_with_right_total(self):
        origin = self.trace["pairs"]["fine"]["stages"][1]["sources"]
        origin[0], origin[1] = origin[1], origin[0]
        self.check_failure("wrong work contribution")

    def test_reject_false_pass_or_failure(self):
        self.weighted["passed"] = False
        with self.assertRaisesRegex(ValueError, "inconsistent decision"):
            inspect(self.weighted)

    def test_full_viewer_matches_sources(self):
        data = payload()
        self.assertEqual(len(data), 2)
        self.assertEqual(data[0]["scores"][1], data[1]["scores"][0])
        self.assertEqual(data[0]["input_sha256"][1], data[1]["input_sha256"][0])
        self.assertEqual(PAGE.read_bytes(), render(data))
        for trial in data:
            for score in trial["scores"]:
                self.assertEqual(
                    len(score["issues"]), 22 + 154 - score["passed"] - score["common"]
                )

    def test_page_contains_standalone_checked_data(self):
        trace = compare(self.trace, self.base, self.weighted)
        self.assertEqual([s["attempts"] for s in trace["scores"]], [15729, 15750])
        self.assertTrue(all(s["success"] for s in trace["scores"]))
        page = render([trace])
        self.assertIn(b"weight_closed_slip", page)
        self.assertNotIn(b"@@DATA@@", page)
        self.assertNotIn(b"<script src", page)
