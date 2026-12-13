"""Detect changes to both residual tests and to the selected solver report."""

import gzip
import json
import unittest

from column_audit import attempted, decision
from compare import load
from experiment import HERE
from live_effect import metrics


class Correction(unittest.TestCase):
    def setUp(self):
        base = HERE / "column-first"
        with gzip.open(base / "trial.jsonl.gz") as f:
            self.solutions = attempted([json.loads(line) for line in f])
        row = load(base / "summary.json")["interventions"][0]
        self.args = [
            row[k]
            for k in (
                "measured_before",
                "compensated_before",
                "measured_after",
                "compensated_after",
                "used",
                "updates",
            )
        ]

    def verify(self):
        return decision(3, self.solutions, *self.args)

    def test_selected(self):
        self.assertEqual(self.verify()["newton_iteration"], 2)

    def test_not_better_in_both_norms(self):
        self.args[3] = self.args[1]
        with self.assertRaisesRegex(ValueError, "decision"):
            self.verify()

    def test_still_above_tolerance(self):
        self.args[2] = 1.01e-10
        with self.assertRaisesRegex(ValueError, "decision"):
            self.verify()

    def test_different_sweep_count(self):
        self.args[-1].pop()
        with self.assertRaisesRegex(ValueError, "decision"):
            self.verify()

    def test_misreported_true_residual(self):
        self.solutions[-1]["linear_solve"]["true_relative_residual"] = self.args[3]
        with self.assertRaisesRegex(ValueError, "selected candidate"):
            self.verify()

    def test_failed_guard_cannot_end_solve(self):
        self.args[3] = self.args[1]
        self.args[4] = False
        with self.assertRaisesRegex(ValueError, "unused correction"):
            self.verify()
        self.solutions[-1]["linear_solve"]["iterations"] = 1502
        self.verify()


class SwitchEffect(unittest.TestCase):
    def test_archived_attempts(self):
        base = HERE / "live-effect"
        summary = load(base / "summary.json")
        for name in ("live", "baseline"):
            with gzip.open(base / (name + ".jsonl.gz")) as f:
                rows = [json.loads(x) for x in f]
            first = 0
            attempts = []
            for i, row in enumerate(rows):
                if row["kind"] in ("accepted", "rejected"):
                    attempts.append(metrics(rows[first : i + 1], name == "live"))
                    first = i + 1
            self.assertEqual(attempts, [r[name] for r in summary["attempts"]])
            if name == "live":
                with self.assertRaisesRegex(ValueError, "schedule"):
                    metrics(rows, False)
