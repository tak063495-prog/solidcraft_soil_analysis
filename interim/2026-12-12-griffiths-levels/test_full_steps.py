"""Stop at the first different gravity trial and keep rejected work distinct."""

import json
import unittest

from audit_level import HERE, sha
from full_steps import compare, residuals
from secant_path import read


def row(start=0, target=0.25, outcome="accepted", solves=1):
    return {
        "start": start,
        "target": target,
        "outcome": outcome,
        "solves": solves,
        "max_partitions": 2,
    }


class StepTests(unittest.TestCase):
    def test_shared_targets_do_not_rejoin_different_paths(self):
        common = row()
        last = row(0.5, 0.75)
        full = [common, row(0.25, 0.5), last]
        for other in (row(0.25, 0.5, "line_search"), row(0.25, 0.375)):
            with self.subTest(other=other):
                half = [common, other, last]
                record = compare(full, half, [[1]] * 3, [[1]] * 3)
                self.assertEqual(record["matched_attempts"], 1)
                self.assertEqual(record["first_different_step"]["attempt"], 2)
                self.assertEqual(record["iteration_differences"], [])
        missing = compare(full, [common], [[1]] * 3, [[1]])
        self.assertIsNone(missing["first_different_step"]["half"])

    def test_line_search_has_no_force_after_its_failed_solve(self):
        a = row(outcome="line_search", solves=2)
        a["last_relative_force"] = 0.01
        b = row(outcome="newton_limit", solves=2)
        events = [
            {"kind": "newton", "relative_force_residual": 0.1},
            {"kind": "newton", "relative_force_residual": 0.01},
            {"kind": "rejected"},
        ]
        raw = b"".join(json.dumps({"progress": e}).encode() + b"\n" for e in events)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            residuals(raw, [a, a])
        full = residuals(raw + b'{"progress":', [a])
        record = compare([a], [b], full, [[0.09, 0.02, 0.001]])
        self.assertEqual(record["matched_accepted"], 0)
        self.assertIsNone(record["first_different_step"])
        (diff,) = record["iteration_differences"]
        self.assertEqual(diff["last_shared_iteration"], 1)
        self.assertEqual(diff["half_force_ratio"], 0.02)

    def test_equal_total_does_not_imply_equal_stopping_iterations(self):
        report = read(HERE / "fine-full-6.steps.json")
        self.assertEqual(
            report["full_cost_sha256"], sha(HERE / "fine-full-6.cost.json")
        )
        self.assertEqual(report["half_cost_sha256"], sha(HERE / "fine-cost.json"))
        self.assertEqual(report["matched_attempts"], 50)
        self.assertEqual(report["matched_accepted"], 48)
        self.assertIsNone(report["first_different_step"])
        changes = report["iteration_differences"]
        self.assertEqual([v["attempt"] for v in changes], [22, 23, 45, 48])
        for d, longer, shorter in [
            (changes[2], "full", "half"),
            (changes[3], "half", "full"),
        ]:
            self.assertEqual(d["last_shared_iteration"], 3)
            self.assertEqual(d[longer]["solves"], 4)
            self.assertEqual(d[shorter]["solves"], 3)
            self.assertLessEqual(d[shorter + "_force_ratio"], 1e-8)
            self.assertGreater(d[longer + "_force_ratio"], 1e-8)
