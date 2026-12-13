import unittest
from pathlib import Path

import numpy as np
from compare import events, load
from span import EVIDENCE, METHOD, records
from span_audit import END, SOURCE, history, live, summary
from span_fields import GLOBAL, MATERIAL, categorical, fields, numeric


class SpanTests(unittest.TestCase):
    def test_retained_eight_step_comparison(self):
        path = EVIDENCE / "trials"
        report = load(path / "summary.json")
        endpoint = report.pop("endpoint")
        self.assertEqual(summary(path), report)
        self.assertTrue(report["outcome"]["matched"] and report["same_targets"])
        self.assertNotEqual(report["outcome"]["control"], report["outcome"]["state"])
        for key, total in (("original", 36756), ("candidate", 2802)):
            row = report[key]
            self.assertEqual(
                (row["accepted"], len(row["attempts"]), row["corrections"]), (8, 8, 71)
            )
            self.assertEqual(row["completed_gmres_iterations"], total)
        self.assertEqual(endpoint["points"], 129600)
        self.assertEqual(endpoint["nodes"], 9963)
        returns = endpoint["last_return"]
        self.assertEqual(returns["mismatches"], 0)
        self.assertEqual(returns["control"], returns["candidate"])
        self.assertEqual(sum(returns["control"].values()), endpoint["points"])
        self.assertEqual(endpoint["fields"].keys(), GLOBAL.keys() | MATERIAL.keys())
        for k, shape in {**GLOBAL, **MATERIAL}.items():
            item = endpoint["fields"][k]
            self.assertEqual(item["components"], np.prod(shape))
            self.assertLessEqual(item["max_absolute"], item["difference_norm"])
            if not item["reference_norm"]:
                self.assertIsNone(item["relative_norm"])
            else:
                self.assertEqual(
                    item["relative_norm"],
                    item["difference_norm"] / item["reference_norm"],
                )
            if item["max_index"] is not None:
                for i, n in zip(item["max_index"], shape, strict=True):
                    self.assertIn(i, range(n))
                a, b = item["at_maximum"]
                self.assertEqual(abs(b - a), item["max_absolute"])
        self.assertEqual(endpoint["fields"]["displacement_m"]["max_index"], [5466, 0])
        self.assertEqual(
            endpoint["fields"]["effective_stress_compression_positive_kpa"][
                "max_index"
            ],
            [44441, 0],
        )

    def test_live_span_is_bound_to_adjacent_generations(self):
        a, b = records()
        self.assertEqual((a["generation"], b["generation"]), (4, 5))
        report = history(live(), "ilu0")
        self.assertEqual(report["progress"], END)
        self.assertEqual(report["accepted"], 8)
        self.assertEqual(report["corrections"], 71)
        self.assertEqual(report["completed_gmres_iterations"], 36756)
        self.assertEqual(
            [x["corrections"] for x in report["attempts"]], [8, 8, 8, 9, 9, 10, 9, 10]
        )
        self.assertEqual(len(events(EVIDENCE / "live.jsonl")), 167)

    def test_trial_cannot_be_relabelled_or_truncated(self):
        rows = events(SOURCE)[1:-1]
        self.assertEqual(history(rows, "ilut")["completed_gmres_iterations"], 319)
        self.assertEqual(SOURCE.name, METHOD + ".jsonl")
        with self.assertRaisesRegex(ValueError, "bad linear"):
            history(rows, "ilu0")
        with self.assertRaisesRegex(ValueError, "unfinished"):
            history(rows[:-1], "ilut")
        with self.assertRaisesRegex(ValueError, "boundary"):
            history(rows[1:], "ilut")

    def test_rejection_preserves_parent_and_does_not_hide_failed_solve(self):
        trace = events(EVIDENCE.parent / "screen-evidence/drop3_64.jsonl")
        report = history(
            trace[1:-1], "ilut", begin=trace[0]["held_out"]["progress_from"]
        )
        self.assertEqual(report["accepted"], 0)
        self.assertEqual(report["progress"], trace[-1]["progress"])
        self.assertIn("GMRES iteration limit", report["attempts"][0]["reason"])
        self.assertEqual(report["completed_gmres_iterations"], 79)
        with self.assertRaisesRegex(ValueError, "wrong progress"):
            history(trace[1:-1], "ilut")

    def test_no_force_or_linear_tolerance_change(self):
        series = live()
        series[2]["linear_solve"]["true_relative_residual"] = 1.01e-10
        with self.assertRaisesRegex(ValueError, "bad linear"):
            history(series, "ilu0")
        series = live()
        series[-1]["relative_force_residual"] = series[-2][
            "relative_force_residual"
        ] = 1.01e-8
        with self.assertRaisesRegex(ValueError, "invalid acceptance"):
            history(series, "ilu0")

    def test_endpoint_mismatch_never_reads_fields(self):
        with self.assertRaisesRegex(ValueError, "different endpoint"):
            fields(Path("missing"), {"matched": True, "progress": 0.45})
        with self.assertRaisesRegex(ValueError, "different endpoint"):
            fields(Path("missing"), {"matched": False, "progress": END})

    def test_component_metrics(self):
        x = np.array([[3.0, 4.0], [0.0, 0.0]])
        y = x.copy()
        y[1, 0] = -2.0
        metrics = numeric(x, y, (2, 2))
        self.assertEqual(metrics["reference_norm"], 5.0)
        self.assertEqual(metrics["difference_norm"], 2.0)
        self.assertAlmostEqual(metrics["relative_norm"], 0.4)
        self.assertEqual(metrics["max_index"], [1, 0])
        self.assertEqual(metrics["at_maximum"], [0.0, -2.0])
        self.assertIsNone(numeric(x, x, (2, 2))["max_index"])
        self.assertIsNone(numeric(x * 0, x, (2, 2))["relative_norm"])
        with self.assertRaises(ValueError):
            numeric(x, y, (4,))
        y[1, 1] = np.inf
        with self.assertRaises(ValueError):
            numeric(x, y, (2, 2))

    def test_discrete_differences(self):
        report = categorical(["elastic", "mixed"], ["elastic", "shear_face"])
        self.assertEqual(report["mismatches"], 1)
        self.assertEqual(report["changes"], {"mixed -> shear_face": 1})
        self.assertEqual(report["first_index"], 1)
        with self.assertRaises(ValueError):
            categorical(["elastic"], ["unknown"])
