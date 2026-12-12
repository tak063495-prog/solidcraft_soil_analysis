import unittest

from balance import enforce
from closing_root import BRANCH, CONTROL, EVENT
from factors import GUARD, ORIGINAL, PREDICT, variant
from roots_audit import predict
from uniform import HERE, LEVELS, read, sha


class Factors(unittest.TestCase):
    def test_variant_keeps_one_branch(self):
        self.assertEqual(variant(BRANCH, "slope"), PREDICT)
        self.assertEqual(variant(BRANCH, "distance"), GUARD + ORIGINAL)
        for code, mode in ((BRANCH, "both"), ("", "slope"), (BRANCH * 2, "distance")):
            with self.assertRaises(ValueError):
                variant(code, mode)

    def test_disable_one_sided_formula_without_removing_quadratic(self):
        for gaps in ([2.25, -0.25, -1.25], [3.75, 0.75, -0.75]):
            linear, method = predict(gaps)
            self.assertEqual(method, "linear")
            quadratic, method = predict(gaps, one_sided=False)
            self.assertEqual(method, "quadratic")
            self.assertNotAlmostEqual(linear, quadratic)
            x = quadratic * 2
            a, b, c = gaps
            self.assertAlmostEqual(
                a + x * (b - a) + x * (x - 1) * (a - 2 * b + c) / 2, 0.0, 12
            )

    def test_paired_control(self):
        base = read(HERE / "transfer-baseline.json")
        full = read(HERE / "transfer.json")
        delta = read(HERE / "transfer-impact.json")
        baseline = base["build"]
        old = baseline["compiled"]
        current = read(HERE / "current.json")["build"]["compiled"]
        self.assertEqual(old.keys(), current.keys())
        self.assertEqual({k for k in old if current[k] != old[k]}, {EVENT, CONTROL})
        self.assertEqual(
            baseline["candidate_study_sha256"], sha(HERE / "transfer.json")
        )
        self.assertEqual(baseline["candidate_build_sha256"], full["build_sha256"])
        self.assertEqual(delta["candidate_sha256"], sha(HERE / "transfer.json"))
        self.assertEqual(delta["baseline_sha256"], sha(HERE / "transfer-baseline.json"))
        self.assertEqual(base["common_coordinates"], 1792)
        self.assertEqual(base["meets_on_prefix"], 20)
        self.assertFalse(base["finite_three_level_gate"])
        self.assertEqual(
            {k for k, r in base["fields"].items() if not r["common"]["meets"]},
            {"plastic_slip", "accumulated"},
        )
        for k in ("plastic_slip", "accumulated"):
            a, b = [r["fields"][k]["common"] for r in (base, full)]
            self.assertLess(a["cosine"], 0.0)
            self.assertGreater(b["cosine"], 0.0)
            self.assertGreater(a["observed_order"], b["observed_order"])
            self.assertGreater(a["fine_norm"], b["fine_norm"])
        accepted = attempts = 0
        for n in LEVELS:
            ctrl = base["levels"][str(n)]
            trial = full["levels"][str(n)]
            self.assertTrue(ctrl["complete"])
            enforce(ctrl["reassembly"]["maxima"])
            self.assertEqual(ctrl["reassembly"]["measured"], 1792)
            for key in ("source_sha256", "input_sha256"):
                self.assertEqual(ctrl[key], trial[key])
            for stage in ctrl["stages"]:
                self.assertLessEqual(stage["attempts"], 1787)
                self.assertLessEqual(
                    max(stage["max_slip_ratio"], stage["max_work_ratio"]), 1.0
                )
            accepted += ctrl["accepted"]
            attempts += ctrl["attempts"]
            change = delta["changes"][str(n)]
            a = change["reference_closings"]
            self.assertEqual(a["edge_threshold"], 1 / (n * 64))
            self.assertEqual(len(a["accepted"]), 64)
            self.assertNotIn("linear", a["counts"])
            self.assertLessEqual(
                max(x["edge_distance"] for x in a["accepted"]), a["edge_threshold"]
            )
            changes = change["fields"]
            self.assertEqual(len(changes), 22)
            self.assertEqual(
                {
                    r["first_changed_grid_index"]
                    for r in changes.values()
                    if r["changed_components"]
                },
                {998},
            )
            for key in ("material_return", "contact_status"):
                self.assertEqual(changes[key]["changed_components"], 0)
        self.assertEqual((attempts, accepted), (17760, 16059))
