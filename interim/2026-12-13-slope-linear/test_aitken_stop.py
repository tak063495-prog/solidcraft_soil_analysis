import copy
import unittest
from xml.etree import ElementTree

from aitken_stop_audit import GOAL, PARENT, START, compare, events, load, verify
from aitken_stop_curve import render
from experiment import HERE


class AitkenStop(unittest.TestCase):
    def setUp(self):
        self.folder = HERE / "aitken-stop-evidence"
        self.rows = events(self.folder / "n60.jsonl")

    def test_full_attempt(self):
        result = verify(self.folder)
        self.assertEqual(result, load(self.folder / "summary.json"))
        self.assertEqual(result["parent"], PARENT)
        self.assertEqual(GOAL - START, 1 / 4096)
        self.assertEqual(result["force_from_35"][0], 3.3796258007767924e-8)
        self.assertEqual(result["matched_events"], 72)
        self.assertEqual(result["newton"], 60)
        self.assertFalse(result["accepted"])
        self.assertEqual(result["state"], PARENT)
        self.assertEqual(result["final_force"], 1.2082507561316862e-8)
        self.assertEqual(result["gmres_iterations"], 31551)
        self.assertLessEqual(result["max_linear_residual"], 1e-10)
        self.assertEqual(len(result["force_from_35"]), result["newton"] - 34)
        self.assertEqual(result["extra_completed_gmres_iterations"], 12588)

    def test_cutbacks_and_extension_plot(self):
        chart = render(self.folder)
        self.assertEqual(chart, (self.folder / "force.svg").read_bytes())
        lines = ElementTree.fromstring(chart).findall(".//{*}polyline")
        n = self.rows[-2]["newton_iteration"]
        if n is None:
            n = self.rows[-3]["newton_iteration"]
        self.assertEqual(
            [len(line.attrib["points"].split()) for line in lines], [16, 16, n - 19]
        )

    def test_same_prefix_except_seconds(self):
        self.rows[3]["linear_solve"]["elapsed_seconds"] += 0.5
        compare(self.folder, self.rows)
        self.rows[3]["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "prefix"):
            compare(self.folder, self.rows)

    def test_wrong_settings_or_parent(self):
        for edit in (
            lambda src: src.update(parent="0" * 64),
            lambda src: src.update(prefix="0" * 64),
            lambda src: src["settings"].update(maximum_newton_iterations=61),
            lambda src: src["settings"].update(relative_force_tolerance=1e-7),
            lambda src: src["settings"]["linear_solver"]["options"].update(restart=180),
        ):
            rows = copy.deepcopy(self.rows)
            edit(rows[0])
            with self.assertRaisesRegex(ValueError, "initial state or options"):
                compare(self.folder, rows)

    def test_missing_or_changed_extra_iterations(self):
        for edit in (
            lambda rows: rows.pop(73),
            lambda rows: rows[73]["linear_solve"].update(
                true_relative_residual=1.01e-10
            ),
            lambda rows: rows[73]["linear_solve"].update(restarts=100),
            lambda rows: rows[74].update(progress=START),
            lambda rows: rows[-3].update(relative_force_residual=1.2e-8),
            lambda rows: rows[-1].update(progress=1.0),
            lambda rows: rows[-1].update(accepted=not rows[-1]["accepted"]),
        ):
            rows = copy.deepcopy(self.rows)
            edit(rows)
            with self.assertRaises(ValueError):
                compare(self.folder, rows)


if __name__ == "__main__":
    unittest.main()
