"""Check the immutable 1/256 path and guard against shifted fixed-width endpoints."""

import gzip
import json
import unittest
from pathlib import Path

from spacing import END, START, driver, solver
from spacing_audit import compare, interval, reference


class SpacingTests(unittest.TestCase):
    def test_fixed_width_evidence(self):
        folder = Path(__file__).with_name("spacing-evidence")
        summary = json.loads((folder / "summary.json").read_bytes())
        binary = json.loads((folder / "build.json").read_bytes())["binary"]
        logs = {
            mode: [
                json.loads(line)
                for line in gzip.decompress(
                    (folder / (mode + ".jsonl.gz")).read_bytes()
                ).splitlines()
            ]
            for mode in ("coarse", "fine")
        }
        reports = compare(logs, binary, logs["fine"][0]["settings"])
        self.assertEqual(reports, summary["reports"])
        for mode, n, iterations in (("coarse", 4, 9800), ("fine", 16, 21579)):
            row = reports[mode]
            self.assertTrue(row["matched"])
            self.assertEqual((row["accepted"], row["gmres"]), (n, iterations))
        coarse, fine = (summary["fields"][m] for m in ("coarse", "fine"))
        for k in ("displacement_m", "equivalent_plastic_strain"):
            self.assertLess(
                fine["fields"][k]["relative_norm"], coarse["fields"][k]["relative_norm"]
            )
        self.assertEqual(
            [d["last_return"]["mismatches"] for d in (coarse, fine)], [66, 42]
        )

    def test_stored_middle_width(self):
        _, body = reference()
        report = interval("reference", body)
        self.assertEqual(report["progress"], END)
        self.assertTrue(report["matched"])
        self.assertEqual(report["width"], 1 / 256)
        self.assertEqual(
            (report["accepted"], report["solves"], report["gmres"]), (8, 30, 12974)
        )

    def test_wrong_width_or_reason(self):
        _, body = reference()
        with self.assertRaisesRegex(ValueError, "width"):
            interval("fine", body)
        bad = {
            "kind": "outcome",
            "progress": END,
            "accepted": 8,
            "attempts": 8,
            "reason": "fixed width rejected",
        }
        with self.assertRaisesRegex(ValueError, "termination"):
            interval("reference", body, bad)

    def test_inconsistent_force_and_stage(self):
        _, body = reference()
        body[-1]["relative_force_residual"] = 0.0
        with self.assertRaisesRegex(ValueError, "inconsistent acceptance"):
            interval("reference", body)
        _, body = reference()
        for ev in body:
            ev["stage_index"] = 1
        with self.assertRaisesRegex(ValueError, "not a geostatic trial"):
            interval("reference", body)

    def test_rejection_does_not_count_as_endpoint(self):
        _, body = reference()
        first = next(i for i, row in enumerate(body) if row["kind"] == "accepted")
        rows = body[: first + 1]
        rows[-1].update(
            kind="rejected",
            reason="numerical solve failed: line search",
            newton_iteration=None,
            relative_force_residual=None,
        )
        event = {
            "kind": "outcome",
            "accepted": 0,
            "attempts": 1,
            "progress": START,
            "reason": "fixed width rejected",
        }
        answer = interval("reference", rows, event)
        self.assertFalse(answer["matched"])
        self.assertGreater(answer["gmres"], 0)
        with self.assertRaisesRegex(ValueError, "retry"):
            interval("reference", body)

    def test_probe_retains_checkpoint_validation(self):
        entry = driver()
        self.assertIn(b"assert!(settings.geostatic_retain_iterate)", entry)
        self.assertIn(b"assert_eq!(count, 59);", entry)
        code = solver()
        self.assertLess(
            code.index(b"geostatic checkpoint path endpoint mismatch"),
            code.index(b"unexpected diagnostic interval"),
        )
