"""Verify the fresh trace separately from the historical P20 parents."""

import json
import tempfile
import unittest
from pathlib import Path

# Import this directory’s verifier before P7 adds its own verify.py to sys.path.
from verify import equal

import holdout
import native
from band import HERE, records


class WindowsReplay(unittest.TestCase):
    def test_source_and_entry(self):
        holdout.verify_entry(holdout.WINDOWS)
        with self.assertRaises(ValueError):
            holdout.verify_entry(holdout.TRACE)
        with self.assertRaises(ValueError):
            holdout.require_entry(
                {
                    "span": [0.0, 1 / 2048, 1 / 1024],
                    "labels": [["slip"] * 31 + ["stick"]],
                }
            )
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            self.assertEqual(len(native.inputs(folder, holdout.WINDOWS)), 447)
            first = json.loads((folder / "parents.jsonl").read_text().splitlines()[0])
            self.assertEqual(len(first["points"]), 32)
            self.assertTrue(
                all(q["accumulated_plastic_slip_m"] == 1.0 for q in first["points"])
            )

    def test_independent_parent_predictions(self):
        rows = records(HERE / "windows-parent.jsonl.gz")
        equal(holdout.predict(holdout.WINDOWS), rows)
        result = holdout.score(rows, holdout.WINDOWS)
        saved = json.loads((HERE / "windows-score.json").read_bytes())
        native_score = json.loads((HERE / "windows-native.json").read_bytes())
        self.assertLess(
            max(native_score["max_ratio_difference_from_python"].values()), 1e-7
        )
        for k, item in result.items():
            equal(item, saved[str(k)])
            for name in (
                "count",
                "rejected",
                "false_positive",
                "false_negative",
                "slip_verdict_errors",
                "work_verdict_errors",
            ):
                self.assertEqual(item[name], native_score["score"][str(k)][name])
        self.assertEqual([result[k]["rejected"] for k in [9, 10]], [15, 3])
        self.assertEqual(result[10]["events"][0]["attempt"], 847)
        with self.assertRaises(AssertionError):
            holdout.score(rows, holdout.TRACE)


if __name__ == "__main__":
    unittest.main()
