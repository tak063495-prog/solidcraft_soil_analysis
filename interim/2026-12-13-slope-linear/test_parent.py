import unittest

from compare import events, load
from parent_audit import compare_trials, summarize
from parent_probe import FOLDER, PLAN

STORED = FOLDER / "trials"


class ParentTests(unittest.TestCase):
    def setUp(self):
        self.build = load(STORED / "build.json")
        self.rows = {key: events(STORED / (key + ".jsonl")) for key in PLAN}

    def test_check_retained_pair(self):
        data = summarize(STORED)
        self.assertEqual(data, load(STORED / "summary.json"))
        self.assertEqual((data["generation"], data["matched_control_events"]), (4, 19))
        left, right = (data["runs"][k] for k in PLAN)
        self.assertEqual(left["parent"], right["parent"])
        self.assertNotEqual(left["state"], right["state"])
        self.assertEqual(
            (left["gmres_iterations"], right["gmres_iterations"]), (4061, 319)
        )
        for case in (left, right):
            self.assertTrue(case["accepted"])
            self.assertEqual(case["newton"], 8)
            self.assertLessEqual(case["max_linear_residual"], 1e-10)
            self.assertLessEqual(case["final_force"], 1e-8)

    def test_identical_but_wrong_parents_rejected(self):
        for history in self.rows.values():
            history[0]["parent"] = "f" * 64
        with self.assertRaisesRegex(ValueError, "invalid parent"):
            compare_trials(self.build, self.rows)

    def test_control_requires_live_trace(self):
        self.rows["ilu0"][3]["linear_solve"]["elapsed_seconds"] += 50
        compare_trials(self.build, self.rows)
        self.rows["ilu0"][3]["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "control differs"):
            compare_trials(self.build, self.rows)

    def test_reject_old_point_and_changed_precision(self):
        for key in PLAN:
            with self.subTest(key=key):
                source = self.rows[key][0]
                old = source["held_out"]["progress_from"]
                source["held_out"]["progress_from"] = 0.4716796875
                with self.assertRaisesRegex(ValueError, "parent or options"):
                    compare_trials(self.build, self.rows)
                source["held_out"]["progress_from"] = old
        self.rows[PLAN[1]][0]["settings"]["relative_linear_tolerance"] = 1e-8
        with self.assertRaisesRegex(ValueError, "parent or options"):
            compare_trials(self.build, self.rows)

    def test_build_must_match(self):
        self.build["files"]["src/stages/trial.rs"] = "a" * 64
        with self.assertRaisesRegex(ValueError, "different diagnostic"):
            compare_trials(self.build, self.rows)
