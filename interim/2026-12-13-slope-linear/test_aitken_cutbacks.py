import copy
import unittest

from aitken_cutback_audit import HERE, MODES, audit, events, load, plot, verify


class CutbackAudit(unittest.TestCase):
    def setUp(self):
        self.folder = HERE / "aitken-cutback-evidence"
        self.build = load(self.folder / "build.json")
        self.rows = events(self.folder / "d1024.jsonl")

    def test_verified_extensions(self):
        result = verify(self.folder)
        self.assertEqual(result, load(self.folder / "summary.json"))
        self.assertEqual(plot(result), (self.folder / "force.svg").read_bytes())
        runs = result["runs"]
        for i, mode in enumerate((*MODES, "d4096")):
            row = runs[mode]
            self.assertEqual(row["matched_events"], 72)
            self.assertEqual(row["target"] - row["start"], 1 / (1024 << i))
            self.assertLessEqual(row["max_linear_residual"], 1e-10)
            self.assertEqual(row["accepted"], row["final_force"] <= 1e-8)
            self.assertEqual(len(row["force_from_35"]), row["newton"] - 34)
        self.assertTrue(runs["d1024"]["accepted"])
        self.assertEqual(runs["d1024"]["newton"], 38)
        self.assertEqual(runs["d1024"]["extra_completed_gmres_iterations"], 1575)
        self.assertFalse(runs["d4096"]["accepted"])

    def test_swapped_cases_and_changed_code(self):
        with self.assertRaises(ValueError):
            audit(self.build, "d2048", self.rows)
        self.build["files"]["src/stages.rs"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "different code"):
            audit(self.build, "d1024", self.rows)

    def test_history_and_acceptance(self):
        for edit in (
            lambda r: r[0].update(kept=296),
            lambda r: r[0].update(prefix="0" * 64),
            lambda r: r[0]["settings"].update(maximum_newton_iterations=62),
            lambda r: r[72].update(relative_force_residual=1.5e-8),
            lambda r: r[73]["linear_solve"].update(true_relative_residual=2e-10),
            lambda r: r[-1].update(state=r[0]["parent"]),
            lambda r: r[-1].update(progress=1.0),
        ):
            rows = copy.deepcopy(self.rows)
            edit(rows)
            with self.assertRaises(ValueError):
                audit(self.build, "d1024", rows)


if __name__ == "__main__":
    unittest.main()
