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

    def test_displacement_requires_all_depths_and_correct_peaks(self):
        data = validation.evidence("displacement.json.gz")
        validation.displacement(data)
        d = data["sides"]["minus"]["6"]
        self.assertEqual(d["peaks"]["max_node_fm"], [652027, 3715])
        d["peaks"]["max_node_fm"][1] += 1
        with self.assertRaisesRegex(ValueError, "peak"):
            validation.displacement(data)
        data["sides"]["minus"].pop("6")
        with self.assertRaisesRegex(ValueError, "quadrature"):
            validation.displacement(data)

    def test_displacement_rejects_wrong_history(self):
        data = validation.evidence("displacement.json.gz")
        rows = data["sides"]["plus"]["4"]["rows"]
        rows[3][3] = 0
        with self.assertRaisesRegex(ValueError, "norm"):
            validation.displacement(data)
        rows.pop()
        with self.assertRaisesRegex(ValueError, "history"):
            validation.displacement(data)

    def test_forbid_late_gravity_and_duplicate_strength_records(self):
        pair = validation.evidence("pairs.json")
        mesh = self.paths["mesh"]
        validation.reduction(pair, mesh)
        row = pair["paths"]["land4"]["history"][-1]
        row[0] = 0.99
        with self.assertRaisesRegex(ValueError, "sequence"):
            validation.reduction(pair, mesh)
        row[0] = 1
        pair["pairs"][0]["step_counts"] = [4, 4]
        with self.assertRaisesRegex(ValueError, "refinement"):
            validation.reduction(pair, mesh)

    def test_reduction_must_not_rewrite_the_shared_prefix(self):
        pair = validation.evidence("pairs.json")
        pair["paths"]["land1"]["history"][2][2] += 1.0
        with self.assertRaisesRegex(ValueError, "prefix"):
            validation.reduction(pair, self.paths["mesh"])

    def test_fixed_gravity_completion_and_matched_steps(self):
        raw = validation.evidence("gravity.json")
        cases = validation.gravity(raw, raw["mesh"])
        self.assertIsNone(cases[2]["difference"])
        raw["differences"]["124"] = raw["differences"]["123"]
        with self.assertRaises(ValueError):
            validation.gravity(raw, raw["mesh"])
        refined = validation.evidence("bisected.json")
        source = cases[2]["paths"][0]
        self.assertIsNotNone(validation.bisected(refined, source, raw["mesh"]))
        refined["refined"]["history"][15][0] -= 1e-5
        with self.assertRaises(ValueError):
            validation.bisected(refined, source, raw["mesh"])

    def test_fixed_boundary_requires_verified_targets(self):
        raw = validation.evidence("boundary.json")
        source = validation.evidence("gravity.json")["paths"]["cross124s16k0"]
        self.assertEqual(validation.boundary(raw, source, raw["mesh"]), raw)
        path = raw["paths"]["fine133"]
        old = path["history"][0][0]
        path["history"][0][0] -= 1e-7
        with self.assertRaises(ValueError):
            validation.boundary(raw, source, raw["mesh"])
        path["history"][0][0] = old
        path["rust"]["relative_free_residual"] = 1e-9
        with self.assertRaises(ValueError):
            validation.boundary(raw, source, raw["mesh"])

    def test_fixed_boundary_no_final_difference_for_stopped_path(self):
        raw = validation.evidence("boundary.json")
        source = validation.evidence("gravity.json")["paths"]["cross124s16k0"]
        path = raw["paths"]["fine133"]
        path["history"].pop()
        path["rust"].update(
            increments=len(path["history"]), progress=path["history"][-1][0]
        )
        with self.assertRaisesRegex(ValueError, "requires both paths"):
            validation.boundary(raw, source, raw["mesh"])
        raw["comparisons"]["133"] = None
        self.assertIsNotNone(validation.boundary(raw, source, raw["mesh"]))

    def test_alternative_schedule_needs_shared_prefix(self):
        raw = validation.evidence("boundary.json")
        source = validation.evidence("gravity.json")["paths"]["cross124s16k0"]
        raw["paths"]["alt134"]["history"][54][1] += 0.01
        with self.assertRaisesRegex(ValueError, "different cutback"):
            validation.boundary(raw, source, raw["mesh"])

    def test_no_missing_midpoint_at_fixed_130(self):
        source = validation.evidence("schedule.json")["paths"]["grid130"]
        raw = validation.evidence("refined130.json")
        result = validation.refinement130(raw, source, raw["mesh"])
        self.assertEqual(result["path"]["rust"]["increments"], 102)
        raw["refined"]["history"][-1][0] = 0.99999
        raw["refined"]["rust"]["progress"] = 0.99999
        with self.assertRaises(ValueError):
            validation.refinement130(raw, source, raw["mesh"])

    def test_incoming_requires_both_directions_and_a_verified_predecessor(self):
        feedback = validation.evidence("feedback-877.json")
        result = validation.incoming(feedback, 876)
        self.assertEqual(set(result), {"plus", "minus"})
        with self.assertRaises(ValueError):
            validation.incoming({"plus": feedback["plus"]}, 876)
        feedback["minus"]["after"] = {"status": "below"}
        with self.assertRaises(ValueError):
            validation.incoming(feedback, 876)
        feedback["minus"].pop("after")
        feedback["plus"]["prior"] = "0" * 64
        with self.assertRaises(ValueError):
            validation.incoming(feedback, 876)

    def test_refinements_share_only_actual_loads(self):
        data = validation.evidence("studies.json")
        base = validation.evidence("boundary.json")
        source = validation.evidence("gravity.json")["paths"]["cross124s16k0"]

        def check():
            return validation.studies(data, base, source)

        self.assertEqual(check()["paths"]["grid1345"]["rust"]["progress"], 1.0)
        self.assertIsNone(data["comparisons"]["quarterB"])
        data["comparisons"]["quarterB"] = data["comparisons"]["halfB"]
        with self.assertRaisesRegex(ValueError, "requires both"):
            check()
        data["comparisons"]["quarterB"] = None
        data["common"]["quarterB"]["rows"][-1]["load"] = 1.0
        with self.assertRaisesRegex(ValueError, "common loads"):
            check()

    def test_only_compare_against_the_expected_history(self):
        data = validation.evidence("studies.json")
        base = validation.evidence("boundary.json")
        source = validation.evidence("gravity.json")["paths"]["cross124s16k0"]

        def check():
            return validation.studies(data, base, source)

        data["paths"]["guided135"]["history"][0][1] += 0.01
        with self.assertRaisesRegex(ValueError, "restart"):
            check()
        data["paths"]["grid1345"]["factor"] = 1.35
        with self.assertRaisesRegex(ValueError, "strength"):
            check()

    def test_continuous_uses_the_actual_chain_and_strict_inequality(self):
        proof = validation.evidence("fixed-876.json")
        slip = validation.evidence("slip.json")
        result = validation.continuous(proof, slip, self.contact)
        self.assertEqual(result["results"]["minus"]["residual"], 98470937)
        proof["sides"]["plus"]["after"]["upper"] = 10**8
        with self.assertRaisesRegex(ValueError, "correction"):
            validation.continuous(proof, slip, self.contact)
        slip["chain"] = "different"
        with self.assertRaisesRegex(ValueError, "endpoint"):
            validation.continuous(proof, slip, self.contact)

    def test_matched_factors_are_evaluated_on_the_entire_reduction(self):
        d = validation.evidence("nested.json")
        fixed = validation.evidence("fixed.json")

        def check():
            return validation.nested(d, fixed, self.paths["mesh"])

        result = check()
        self.assertEqual(
            [len(pair["rows"]) for pair in result["comparisons"]], [19] * 3
        )
        self.assertEqual(
            [
                d["paths"][key]["steps"]
                for key in ("reductions40", "grid2", "fourE", "grid8")
            ],
            [19, 40, 88, 153],
        )
        p = d["paths"]["grid8"]
        old = p["history"][-1][1]
        p["history"][-1][1] = 1.2999
        with self.assertRaisesRegex(ValueError, "extrapolated"):
            check()
        p["history"][-1][1] = old
        d["comparisons"][1]["rows"][0]["max_mm"] = float("nan")
        with self.assertRaisesRegex(ValueError, "invalid point"):
            check()

    def test_missing_strength_knot_or_shared_load_is_rejected(self):
        fixed = validation.evidence("fixed.json")
        for i in (8, 47):
            d = validation.evidence("nested.json")
            d["paths"]["grid2"]["history"][i][2 if i == 8 else 1] += 1e-6
            with self.assertRaises(ValueError):
                validation.nested(d, fixed, self.paths["mesh"])

    def test_page_includes_results(self):
        page = validation.render().decode()
        self.assertNotIn("__EVIDENCE__", page)
        self.assertIn('href="index.html"', page)
        self.assertIn("C-02", page)
        self.assertNotIn("<script src=", page)
