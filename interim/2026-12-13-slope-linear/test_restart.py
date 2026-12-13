import copy
import unittest

from experiment import HERE
from restart_audit import PLAN, compare, events, load, verify, verify_terminal


class RestartTrial(unittest.TestCase):
    def setUp(self):
        self.folder = HERE / "restart-evidence"
        self.build = load(self.folder / "build.json")
        self.reference = verify_terminal(self.folder)
        self.traces = {m: events(self.folder / (m + ".jsonl")) for m in PLAN}

    def test_recorded_minimum_step(self):
        report = verify(self.folder)
        self.assertEqual(report, load(self.folder / "summary.json"))
        self.assertEqual(report["target"] - report["start"], 1 / 4096)
        self.assertEqual(report["untimed_match"], 5)
        runs = report["runs"]
        self.assertFalse(runs["r60"]["accepted"])
        self.assertEqual(runs["r60"]["gmres_iterations"], 3539)
        self.assertIsNone(runs["r60"]["linear_seconds"])
        for mode, total in (("r120", 8580), ("r180", 6164)):
            row = runs[mode]
            self.assertTrue(row["accepted"])
            self.assertEqual(row["gmres_iterations"], total)
            self.assertEqual(row["newton"], 7)
            self.assertLessEqual(row["max_linear_residual"], 1e-10)
            self.assertLessEqual(row["final_force"], 1e-8)
        self.assertEqual(len({r["parent"] for r in runs.values()}), 1)
        self.assertEqual(len({r["state"] for r in runs.values()}), 3)

    def test_timing_only_difference(self):
        self.traces["r60"][3]["linear_solve"]["elapsed_seconds"] += 1.0
        compare(self.build, self.reference, self.traces)
        self.traces["r60"][3]["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "control history"):
            compare(self.build, self.reference, self.traces)

    def test_different_budget_parent_or_tolerance(self):
        for modify in (
            lambda r: r[0]["settings"].update(relative_linear_tolerance=1e-9),
            lambda r: r[0]["settings"]["linear_solver"]["options"].update(restart=60),
            lambda r: r[0].update(parent="0" * 64),
            lambda r: r[3]["linear_solve"].update(restarts=100),
            lambda r: r[3]["linear_solve"].update(true_relative_residual=1.01e-10),
        ):
            traces = copy.deepcopy(self.traces)
            modify(traces["r180"])
            with self.assertRaises(ValueError):
                compare(self.build, self.reference, traces)


if __name__ == "__main__":
    unittest.main()
