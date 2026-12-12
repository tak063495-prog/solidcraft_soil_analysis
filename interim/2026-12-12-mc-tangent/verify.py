"""Fast checks on the retained comparisons. Run from the repository root."""

import hashlib
import json
import math
from pathlib import Path
import statistics
import unittest

from compare import BASE, ORIGINAL, sha
from stage_replay import stable

HERE = Path(__file__).resolve().parent
LEVEL = Path("interim/2026-12-12-griffiths-levels/xy1-ny1/level.json")


def load(path):
    return json.loads(path.read_bytes())


def text_digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


class RetainedComparison(unittest.TestCase):
    def test_all_old_and_new_point_trials(self):
        info = load(HERE / "timings.json")
        self.assertEqual(info["base_commit"], BASE)
        self.assertEqual(info["original_sha256"], ORIGINAL)
        self.assertNotEqual(info["updated_sha256"], ORIGINAL)
        self.assertEqual(info["benchmark_sha256"], text_digest(HERE / "compare_mc.rs"))
        level = load(LEVEL)
        expected_input = level["files_sha256"]["result.json"]
        rows = info["comparisons"]
        self.assertEqual([r["mode"] for r in rows], ["regular", "transition"])
        for row, plastic in zip(rows, (16507, 16836), strict=True):
            self.assertEqual(row["input_sha256"], expected_input)
            self.assertIs(row["all_updates_and_tangent_bits_equal"], True)
            self.assertEqual(row["points"], 32400)
            self.assertEqual(row["errors"], 0)
            self.assertEqual(row["plastic"], plastic)
            self.assertRegex(row["outcomes_sha256"], r"^[a-f0-9]{64}$")
            for key in ("before_seconds", "after_seconds"):
                self.assertEqual(len(row[key]), 4)
                self.assertTrue(all(t > 0 and math.isfinite(t) for t in row[key]))
            self.assertEqual(
                row["ratio_of_medians"],
                statistics.median(row["before_seconds"])
                / statistics.median(row["after_seconds"]),
            )

    def test_stable_comparison_preserves_rejection_and_physics(self):
        def record(t, accepted=False, stress=1.0):
            return {
                "attempts": [{"accepted": accepted, "elapsed_seconds": t}],
                "states": [{"stress": [stress, 0.0, 0.0]}],
            }

        self.assertEqual(stable(record(3)), stable(record(7)))
        self.assertNotEqual(stable(record(3)), stable(record(3, True)))
        self.assertNotEqual(
            stable(record(3)), stable(record(3, stress=math.nextafter(1.0, 2.0)))
        )

    def test_retained_stage_runs(self):
        before = load(HERE / "before.json")
        after = load(HERE / "after.json")
        self.assertIsNone(before["matched_reference_sha256"])
        self.assertEqual(after["matched_reference_sha256"], sha(HERE / "before.json"))
        self.assertNotEqual(before["solver_sha256"], after["solver_sha256"])
        cases = {
            "column": (3, 6, 1),
            "geostatic": (3, 4, 1),
            "wet": (7, 28, 3),
            "partial": (5, 20, 0),
            "slope48-ilu0": (2, 36, 0),
            "slope48-ilut": (2, 36, 0),
        }
        for run in (before, after):
            self.assertRegex(run["solver_sha256"], r"^[a-f0-9]{64}$")
            self.assertEqual(set(run["cases"]), set(cases))
            for name, expected in cases.items():
                row = run["cases"][name]
                self.assertEqual(
                    (row["frames"], row["accepted"], row["rejected"]), expected
                )
                self.assertEqual(len(row["input_sha256"]), 3)
                for digest in [
                    *row["input_sha256"],
                    row["stable_sha256"],
                    row["raw_sha256"],
                ]:
                    self.assertRegex(digest, r"^[a-f0-9]{64}$")
        for name in cases:
            a, b = before["cases"][name], after["cases"][name]
            self.assertEqual(a["input_sha256"], b["input_sha256"])
            self.assertEqual(a["stable_sha256"], b["stable_sha256"])
            self.assertNotEqual(a["raw_sha256"], b["raw_sha256"])


if __name__ == "__main__":
    unittest.main()
