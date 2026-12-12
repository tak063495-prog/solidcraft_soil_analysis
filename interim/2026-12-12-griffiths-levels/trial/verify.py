"""Recompute the one-step comparisons without the original large raw result."""

import json
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from measure import HERE, MODES, summarize, validate

RECORD = HERE.parent / "xy2-cutback.json"


def events(mode):
    return list(map(json.loads, (HERE / (mode + ".jsonl")).read_bytes().splitlines()))


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = json.loads(RECORD.read_bytes())
        cls.h7 = events("h7")

    def test_whole_rejected_trial(self):
        row = validate(self.h7, self.original, "h7")
        self.assertIs(row["accepted"], False)
        self.assertEqual(row["final_force"], 1.1086786385414246e-7)
        self.assertEqual(row["force_increases"], 0)
        self.assertEqual(row["gmres_iterations"], 15996)
        self.assertEqual(row["newton_updates"], 35)
        self.assertLessEqual(row["maximum_linear_residual"], 1e-10)

    def test_stale_or_foreign_records(self):
        for index, key, value in [
            (0, "result", "a" * 64),
            (1, "stage", "wrong"),
            (3, "newton_iteration", 1),
            (7, "progress", 0.5),
            (-2, "kind", "accepted"),
            (-1, "state", "b" * 64),
            (-1, "progress", 1.0),
            (-1, "reason", "converged_material_force"),
            (2, "relative_force_residual", float("nan")),
        ]:
            with self.subTest(index=index, key=key), self.assertRaises(ValueError):
                rows = deepcopy(self.h7)
                rows[index][key] = value
                validate(rows, self.original, "h7")

    def test_required_events_and_unmodified_thresholds(self):
        for i in (3, 5, 7):
            with self.assertRaises(ValueError):
                validate(self.h7[:i] + self.h7[i + 1 :], self.original, "h7")
        for field in (
            "relative_force_tolerance",
            "relative_linear_tolerance",
            "tangent_perturbation",
        ):
            rows = deepcopy(self.h7)
            rows[0]["settings"][field] *= 10
            with self.assertRaises(ValueError):
                validate(rows, self.original, "h7")
        rows = deepcopy(self.h7)
        rows[3]["linear_solve"]["true_relative_residual"] = 2e-10
        with self.assertRaises(ValueError):
            validate(rows, self.original, "h7")

    def test_same_initial_force_is_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in MODES:
                rows = events(name)
                if name == "h8":
                    rows[2]["relative_force_residual"] *= 1.1
                (folder / (name + ".jsonl")).write_text(
                    "".join(json.dumps(row) + "\n" for row in rows)
                )
            with self.assertRaisesRegex(ValueError, "different parent"):
                summarize(folder, RECORD)

    def test_comparison(self):
        report = summarize(HERE, RECORD)
        self.assertEqual(report, json.loads((HERE / "comparison.json").read_bytes()))
        self.assertFalse(report["full_gravity"])
        self.assertEqual(report["five_percent_verdict"], "indeterminate")
        for row in report["rows"].values():
            self.assertEqual(
                (row["linear_dimension"], row["linear_nonzeros"]), (19320, 861944)
            )
            self.assertEqual(row["accepted"], row["final_force"] <= 1e-8)

    def test_alternatives_and_display(self):
        from plot import chart

        for name, updates, linear in (("h8", 17, 8451), ("h9", 9, 4556)):
            row = validate(events(name), self.original, name)
            self.assertTrue(row["accepted"])
            self.assertEqual(row["newton_updates"], updates)
            self.assertEqual(row["gmres_iterations"], linear)
        self.assertEqual(chart(), (HERE / "convergence.svg").read_text(encoding="utf8"))


if __name__ == "__main__":
    unittest.main()
