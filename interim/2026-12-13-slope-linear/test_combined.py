import copy
import unittest

from combined import EVIDENCE_DIR, ORIGINS, PROBE, TRIAL, manifest, references, replay
from combined_audit import live, measure
from compare import events, load


class Combined(unittest.TestCase):
    def test_combined_results(self):
        for label, counts in {"passage": (83, 39925), "middle": (74, 42098)}.items():
            with self.subTest(label=label):
                root = EVIDENCE_DIR / label
                rows = events(root / "trial.jsonl")
                build = load(root / "build.json")
                summary = load(root / "summary.json")
                comparison = summary.pop("comparison")
                self.assertEqual(measure(label, rows, build), summary)
                c = summary["candidate"]
                self.assertEqual(
                    (c["corrections"], c["completed_gmres_iterations"]), counts
                )
                self.assertEqual(
                    (c["accepted"], len(c["attempts"]), summary["seeds"]), (8, 8, 7)
                )
                self.assertTrue(summary["outcome"]["matched"])
                self.assertIsNone(summary["full_gravity_relative_error"])
                baseline, trial = summary["first_forces"]
                self.assertEqual(baseline[0], trial[0])
                for x, y in zip(baseline[1:], trial[1:], strict=True):
                    self.assertLess(y, 0.1 * x)
                self.assertEqual(comparison["last_return"]["count"], 129600)
                self.assertEqual(comparison["last_return"]["mismatches"], 0)
                self.assertEqual(
                    comparison["fields"]["applied_nodal_load_kn"]["max_absolute"], 0
                )
                self.assertLess(
                    comparison["fields"]["displacement_m"]["relative_norm"], 1e-8
                )

    def test_switch_and_origin_are_bound(self):
        root = EVIDENCE_DIR / "passage"
        rows = events(root / "trial.jsonl")
        build = load(root / "build.json")
        i = next(i for i, v in enumerate(rows) if v["kind"] == "enabled")
        for change in ("omit", "duplicate", "tolerance", "first", "parent", "target"):
            copy_rows = copy.deepcopy(rows)
            if change == "omit":
                copy_rows.pop(i)
            elif change == "duplicate":
                copy_rows.insert(i, rows[i])
            elif change == "tolerance":
                copy_rows[i]["settings"]["relative_force_tolerance"] = 1e-6
            elif change == "first":
                copy_rows[2]["relative_force_residual"] *= 1.01
            elif change == "parent":
                copy_rows[0]["result"] = "0" * 64
            else:
                copy_rows[-1]["target_sha256"] = "0" * 64
            with self.subTest(change=change), self.assertRaises(ValueError):
                measure("passage", copy_rows, build)

    def test_reference_intervals(self):
        for label, counts in {"passage": (121, 60009), "middle": (97, 56467)}.items():
            with self.subTest(label=label):
                _, c = live(label)
                self.assertEqual(
                    (c["corrections"], c["completed_gmres_iterations"]), counts
                )
                self.assertEqual(c["progress"], ORIGINS[label][1] + 8 / 1024)
                self.assertEqual((len(c["attempts"]), c["accepted"]), (8, 8))
        self.assertEqual(manifest()[TRIAL], replay.sha(PROBE))
        with self.assertRaises(ValueError):
            references("late")
