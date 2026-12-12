"""Recheck stored histories without compiling or running a solver."""

import tempfile
import unittest
from pathlib import Path

from compare import check, compare, events, load, summarize

RECORD = Path(__file__).resolve().parent / "evidence"


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.rows = events(RECORD / "new-ilut.jsonl")
        self.binary = self.rows[0]["binary"]

    def test_replay_retained_evidence(self):
        summary = summarize(RECORD)
        self.assertEqual(summary, load(RECORD / "comparison.json"))
        for method, iterations in [("ilut", 213), ("ilu0", 4556)]:
            record = summary["runs"][method]
            for result in record.values():
                self.assertTrue(result["accepted"])
                self.assertEqual(result["newton"], 9)
                self.assertEqual(result["gmres_iterations"], iterations)
        self.assertNotEqual(
            summary["runs"]["ilut"]["new"]["state"],
            summary["runs"]["ilu0"]["new"]["state"],
        )

    def test_different_parent_or_settings(self):
        self.rows[0]["settings"]["relative_force_tolerance"] = 1e-6
        with self.assertRaisesRegex(ValueError, "parent or options"):
            check(self.rows, "ilut", self.binary)
        self.rows[0]["settings"]["relative_force_tolerance"] = 1e-8
        self.rows[0]["parent"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "parent or options"):
            check(self.rows, "ilut", self.binary)

    def test_invalid_linear_events(self):
        for key, value in [
            ("method", "csr_gmres_ilu0"),
            ("true_relative_residual", 1.01e-10),
            ("elapsed_seconds", 0.0),
            ("elapsed_seconds", float("inf")),
            ("iterations", 3001),
        ]:
            with self.subTest(key=key, value=value):
                rows = events(RECORD / "new-ilut.jsonl")
                rows[3]["linear_solve"][key] = value
                with self.assertRaises(ValueError):
                    check(rows, "ilut", self.binary)

    def test_invalid_final_force(self):
        self.rows[-1]["force"] = self.rows[-2]["relative_force_residual"] = self.rows[
            -3
        ]["relative_force_residual"] = 1.01e-8
        with self.assertRaisesRegex(ValueError, "acceptance"):
            check(self.rows, "ilut", self.binary)

    def test_timer_is_not_a_numerical_gate(self):
        original = check(self.rows, "ilut", self.binary)
        self.rows[3]["linear_solve"]["elapsed_seconds"] += 120.0
        slower = check(self.rows, "ilut", self.binary)
        self.assertGreater(slower.pop("linear_seconds"), original.pop("linear_seconds"))
        self.assertEqual(slower, original)
        self.rows[3]["linear_solve"]["true_relative_residual"] *= 0.5
        key = "trace_without_binary_and_timings"
        self.assertNotEqual(check(self.rows, "ilut", self.binary)[key], original[key])

    def test_controlled_change(self):
        a, b = (load(RECORD / (k + "-build.json")) for k in ("old", "new"))
        b["files"]["src/stages.rs"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "unexpected code changes"):
            compare(a, b)
        a["files"]["src/stages.rs"] = b["files"]["src/stages.rs"]
        with self.assertRaisesRegex(ValueError, "unexpected code changes"):
            compare(a, b)

    def test_incomplete_trace(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "partial"
            path.write_bytes((RECORD / "new-ilut.jsonl").read_bytes().rstrip())
            with self.assertRaisesRegex(ValueError, "truncated"):
                events(path)


if __name__ == "__main__":
    unittest.main()
