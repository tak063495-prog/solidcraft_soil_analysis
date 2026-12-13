"""Check matching, intervention timing and cutback termination with fixed controls."""

import copy
import gzip
import json
import unittest
from pathlib import Path

from compare import load
from wider_audit import PARENT, START, TARGETS, compare

BASE = Path(__file__).parent / "wider-prefix"


def log(name):
    with gzip.open(BASE / (name + ".jsonl.gz")) as f:
        return [json.loads(x) for x in f]


class Wider(unittest.TestCase):
    def setUp(self):
        self.base = log("original")
        self.trial = log("trial")
        self.settings = load(BASE / "settings.json")
        self.binary = load(BASE / "build.json")["binary"]
        # Synthetic two-rejection trace using both unchanged control stops.
        self.rows = [
            self.trial[0],
            *copy.deepcopy(self.base),
            {
                "kind": "outcome",
                "accepted": False,
                "reason": self.base[-1]["reason"],
                "progress": START,
                "newton": None,
                "force": None,
                "state": PARENT,
            },
        ]

    def check_trace(self):
        return compare(self.rows, self.base, self.settings, self.binary)

    def test_prefix(self):
        s = compare(self.trial, self.base, self.settings, self.binary, prefix=True)
        self.assertEqual(s["matched_events"], 6)
        self.assertEqual(
            load(BASE / "summary.json")["original_reason"], s["original_reason"]
        )
        with self.assertRaises(ValueError):
            compare(self.trial, self.base, self.settings, self.binary)

    def test_rejections(self):
        summary = self.check_trace()
        self.assertEqual([x["matched_events"] for x in summary["attempts"]], [6, 22])
        self.assertEqual(summary["end"], START)
        self.assertFalse(summary["accepted"])

    def test_rollback(self):
        self.rows[-1]["state"] = "f" * 64
        with self.assertRaisesRegex(ValueError, "final state"):
            self.check_trace()

    def test_schedule(self):
        self.rows[0]["settings"]["linear_solver"]["options"][
            "compensate_after_restarts"
        ] = 2
        with self.assertRaisesRegex(ValueError, "settings"):
            self.check_trace()

    def test_threshold(self):
        self.rows[0]["settings"]["relative_linear_tolerance"] = 2e-10
        with self.assertRaisesRegex(ValueError, "settings"):
            self.check_trace()

    def test_force_before_second_switch(self):
        self.rows[-3]["relative_force_residual"] *= 0.99
        with self.assertRaisesRegex(ValueError, "pre-switch"):
            self.check_trace()

    def test_early_termination(self):
        self.rows = self.rows[:8] + self.rows[-1:]
        self.rows[-1]["reason"] = self.rows[-2]["reason"]
        with self.assertRaisesRegex(ValueError, "order"):
            self.check_trace()

    def test_first_acceptance(self):
        # Construct the next correction and a converged Newton step to check
        # that a single accepted trial stops the probe before the cutback.
        solve, newton, done = copy.deepcopy(self.rows[5:8])
        solve["newton_iteration"] = 2
        solve["linear_solve"].update(
            method="csr_gmres_ilu0_then_ilut", iterations=1501, restarts=3
        )
        newton.update(newton_iteration=3, relative_force_residual=1e-9)
        done.update(
            kind="accepted",
            newton_iteration=3,
            relative_force_residual=1e-9,
            reason="converged_material_force",
        )
        outcome = self.rows[-1] | {
            "accepted": True,
            "reason": done["reason"],
            "progress": TARGETS[0],
            "newton": 3,
            "force": 1e-9,
            "state": "e" * 64,
        }
        self.rows = self.rows[:7] + [solve, newton, done, outcome]
        self.assertEqual(self.check_trace()["attempts"][0]["switched_at_newton"], [2])
        solve["linear_solve"]["method"] = "csr_gmres_ilu0"
        with self.assertRaisesRegex(ValueError, "linear solve"):
            self.check_trace()
        solve["linear_solve"].update(iterations=1500, restarts=2)
        with self.assertRaisesRegex(ValueError, "first possible intervention"):
            self.check_trace()
