"""Check the immutable 1/256 path and guard against shifted fixed-width endpoints."""

import unittest

from spacing import END, START, driver, solver
from spacing_audit import interval, reference


class SpacingTests(unittest.TestCase):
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
