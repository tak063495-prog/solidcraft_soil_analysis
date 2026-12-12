import unittest

from compare import events, load
from experiment import HERE
from screen import PLAN, TRIAL, expected_sources
from screen_audit import evaluate, summarize, verify_build

RECORD = HERE / "screen-evidence"


class ScreenTests(unittest.TestCase):
    def test_retained_screen(self):
        result = summarize(RECORD)
        self.assertEqual(result, load(RECORD / "summary.json"))
        runs = result["runs"]
        self.assertEqual(set(runs), set(PLAN))
        for key, iters in {"ilu0": 4556, "ilut": 213, "drop3_200": 353}.items():
            row = runs[key]
            self.assertTrue(row["accepted"])
            self.assertEqual((row["newton"], row["gmres_iterations"]), (9, iters))
            self.assertLessEqual(row["max_linear_residual"], 1e-10)
            self.assertGreater(row["linear_seconds"], 0)
        for key, prefix in [("drop3_64", 79), ("drop4_64", 67)]:
            row = runs[key]
            self.assertFalse(row["accepted"])
            self.assertEqual(row["state"], row["parent"])
            self.assertEqual(row["gmres_iterations"], 3000 + prefix)
            self.assertEqual(row["completed_prefix"]["gmres_iterations"], prefix)
            self.assertGreater(row["failed_solve"]["true_relative_residual"], 1e-10)
            for field in (
                "final_force",
                "linear_seconds",
                "peak_reported_workspace_bytes",
            ):
                self.assertIsNone(row[field])

    def test_rejected_prefix_does_not_certify_trial(self):
        for reason in (
            "GMRES iteration limit 3000; true residual=1e-12",
            "GMRES iteration limit 30; true residual=1e-1",
            "GMRES iteration limit 3000; true residual=1e500",
        ):
            trace = events(RECORD / "drop3_64.jsonl")
            trace[-1]["reason"] = trace[-2]["reason"] = reason
            with self.assertRaises(ValueError):
                evaluate("drop3_64", trace, trace[0]["binary"])
        for key, value in [
            ("state", "0" * 64),
            ("progress", 0.5),
            ("accepted", True),
            ("force", 1e-14),
        ]:
            trace = events(RECORD / "drop3_64.jsonl")
            trace[-1][key] = value
            with self.assertRaises(ValueError):
                evaluate("drop3_64", trace, trace[0]["binary"])

    def test_failure_before_first_correction(self):
        trace = events(RECORD / "drop3_64.jsonl")
        row = evaluate("drop3_64", trace[:3] + trace[-2:], trace[0]["binary"])
        self.assertEqual((row["newton"], row["gmres_iterations"]), (0, 3000))
        self.assertIsNone(row["completed_prefix"]["max_linear_residual"])

    def test_matrix_and_control(self):
        settings = [
            (v["drop_tolerance"], v["fill_limit"])
            for v in PLAN.values()
            if v is not None
        ]
        self.assertCountEqual(
            settings, [(d, n) for d in (1e-4, 1e-3) for n in (64, 200)]
        )
        for key in ("ilut", "ilu0"):
            trace = events(HERE / f"evidence/new-{key}.jsonl")
            self.assertTrue(evaluate(key, trace, trace[0]["binary"])["accepted"])
            trace[3]["linear_solve"]["iterations"] += 1
            with self.assertRaisesRegex(ValueError, "different control"):
                evaluate(key, trace, trace[0]["binary"])

    def test_no_unrelated_source_changes(self):
        previous = load(HERE / "evidence/new-build.json")
        previous["plan"] = list(PLAN)
        inputs = expected_sources()
        self.assertEqual(
            {k for k in inputs if inputs[k] != previous["files"][k]}, {TRIAL}
        )
        with self.assertRaisesRegex(ValueError, "different sources"):
            verify_build(previous)
        previous["files"] = inputs
        verify_build(previous)
        previous["plan"].pop()
        with self.assertRaisesRegex(ValueError, "different plan"):
            verify_build(previous)

    def test_no_relabelled_settings(self):
        trace = events(HERE / "evidence/new-ilut.jsonl")
        for key in ["drop3_64", "drop4_64", "drop3_200", "ilu0"]:
            with self.assertRaisesRegex(ValueError, "parent or options"):
                evaluate(key, trace, trace[0]["binary"])
