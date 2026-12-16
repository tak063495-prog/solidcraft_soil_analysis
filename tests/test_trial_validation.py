"""Control, diagnostic, and miniature-slip boundary regressions."""

import copy
import unittest

from scripts import trial_validation as validation


class Conditions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.contact = validation.evidence("contact.json.gz")
        cls.paths = validation.evidence("controls.json")
        cls.fixed = validation.evidence("slope.json")
        cls.static = validation.evidence("static.json")

    def test_replay_fields_are_separate(self):
        result = validation.slope(self.paths, self.fixed, self.static)
        self.assertEqual(len(result["paths"]), 6)
        self.assertTrue(all(x["rust"]["progress"] == 1 for x in result["paths"][:2]))
        self.assertLess(result["paths"][-1]["rust"]["progress"], 1.0)
        self.assertEqual(result["static"]["stress_only"]["load_fraction"], 1.0)
        self.assertLess(result["static"]["section"]["exclusion"]["ratio_upper"], 1.0)

    def test_incomplete_baseline_is_not_a_limit_case(self):
        controls = copy.deepcopy(self.paths)
        case = controls["cases"][0]
        case["history"].pop()
        case["rust"]["increments"] -= 1
        case["rust"]["progress"] = case["history"][-1][0]
        with self.assertRaisesRegex(ValueError, "baseline"):
            validation.slope(controls, self.fixed, self.static)

    def test_diagnostic_residual_is_still_mandatory(self):
        fixed = copy.deepcopy(self.fixed)
        fixed["history"][-1][-1] = 1.0e-9
        with self.assertRaisesRegex(ValueError, "increment"):
            validation.slope(self.paths, fixed, self.static)

    def test_exclusion_fails_at_equality(self):
        data = copy.deepcopy(self.static)
        witness = data["section"]["exclusion"]
        witness["work_upper_ticks"] = witness["gravity_ticks"]
        with self.assertRaisesRegex(ValueError, "bracket"):
            validation.slope(self.paths, self.fixed, data)

    def test_different_mesh(self):
        data = copy.deepcopy(self.paths)
        data["mesh"] = "changed"
        with self.assertRaisesRegex(ValueError, "benchmark"):
            validation.slope(data, self.fixed, self.static)

    def test_all_steps_and_failures_visible(self):
        c = validation.contact(self.contact)
        for side, failed in (("plus", 7), ("minus", 10)):
            summary = c["stats"][side]
            self.assertEqual(len(summary["P8"][0]["failed"]), failed)
            for j, small in enumerate((12, 21)):
                self.assertEqual(summary["d5"][j]["small"], small)
                self.assertEqual(summary["d5"][j]["passed"] + c["zero"], 4156)
                self.assertLess(summary["d5"][j]["peak"], summary["d4"][j]["peak"])
        self.assertGreater(c["strict864"]["minus"]["p8"]["lower_ppb"], 10**6)
        self.assertLess(c["strict864"]["minus"]["5"]["upper_ppb"], 10**6)

    def test_small_relative_pass_cannot_hide_absolute_failure(self):
        c = copy.deepcopy(self.contact)
        entry = c["series"]["plus"]["d5"][0][0]
        self.assertLess(entry[2], c["small_fm"])
        entry[1] = c["limit_fm"] + 1
        stats = c["stats"]["plus"]["d5"][0]
        stats["worst"] = entry[1]
        stats["passed"] -= 1
        with self.assertRaisesRegex(ValueError, "incomplete d5"):
            validation.contact(c)

    def test_missing_end_or_weakened_tolerance(self):
        c = copy.deepcopy(self.contact)
        c["relative_ppb"] += 1
        with self.assertRaises(ValueError):
            validation.contact(c)
        c["relative_ppb"] -= 1
        c["series"]["minus"]["d5"].pop()
        with self.assertRaises(ValueError):
            validation.contact(c)

    def test_page_includes_results(self):
        page = validation.render().decode()
        self.assertNotIn("__EVIDENCE__", page)
        self.assertIn('href="index.html"', page)
        self.assertIn("C-02", page)
        self.assertNotIn("<script src=", page)
