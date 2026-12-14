import copy
import gzip
import json
import unittest

from bridge_audit import ARCHIVE
from bridge_hold import verify
from bridge_hold_record import EVIDENCE, inspect
from compare import load


class ReplayTests(unittest.TestCase):
    def test_full_gravity_and_hold_match_recorded_equilibrium(self):
        receipt = inspect(EVIDENCE, 4096)
        end = load(ARCHIVE / "4096" / "summary.json")["sealed"]
        self.assertEqual(receipt["increments"], 28)
        self.assertEqual(receipt["last_checkpoint"], end["file"])
        self.assertEqual(receipt["recomputed"]["state"], end["state"])
        self.assertTrue(receipt["recomputed"]["complete"])
        self.assertEqual(
            receipt["recomputed"]["physical"], end["attempt"]["relative_force_residual"]
        )
        self.assertEqual(
            receipt["hold"][-1]["relative_force_residual"],
            receipt["recomputed"]["physical"],
        )
        self.assertEqual(
            receipt["result"],
            "983cc8bf59e4c0efcc49ab5b1227ccdbbfa4903fb8ae9d26351ec5494d3d3fd9",
        )

    def test_incomplete_or_changed_hold_cannot_count_as_complete(self):
        rows = [
            json.loads(s)
            for s in gzip.decompress(
                (EVIDENCE / "4096.jsonl.gz").read_bytes()
            ).splitlines()
        ]
        build = load(EVIDENCE / "build.json")
        for k, key, value in [
            (-5, "stage_index", 0),
            (-4, "relative_force_residual", 0.0),
            (-3, "stage", "other"),
            (-3, "reason", "failed"),
            (-2, "physical", 1.0),
            (-1, "file", ""),
        ]:
            bad = copy.deepcopy(rows)
            bad[k][key] = value
            with self.assertRaises(ValueError):
                verify(bad, 4096, build)
        with self.assertRaises(ValueError):
            verify(rows[:-5] + rows[-2:], 4096, build)

    def test_replay_after_large_jump_matches_4094(self):
        report = inspect(EVIDENCE, 4094)
        self.assertEqual(report["increments"], 26)
        self.assertEqual(report["hold"], [])
        self.assertIsNone(report["result"])
        checkpoint = load(ARCHIVE / "4094" / "summary.json")["sealed"]
        self.assertEqual(report["last_checkpoint"], checkpoint["file"])
        self.assertEqual(report["recomputed"]["state"], checkpoint["state"])
        self.assertEqual(report["recomputed"]["ledger"], checkpoint["ledger"])
        self.assertFalse(report["recomputed"]["complete"])

    def test_uninterrupted_replay_matches_every_checkpoint(self):
        report = inspect(EVIDENCE, 4091)
        self.assertFalse(report["recomputed"]["complete"])
        self.assertIsNone(report["result"])
        self.assertEqual(report["hold"], [])
        self.assertEqual(report["increments"], 23)
        self.assertEqual(
            report["last_checkpoint"],
            load(ARCHIVE / "4091/summary.json")["sealed"]["file"],
        )

    def test_changed_predictions_or_acceptance_are_rejected(self):
        rows = [
            json.loads(s)
            for s in gzip.decompress(
                (EVIDENCE / "4091.jsonl.gz").read_bytes()
            ).splitlines()
        ]
        build = load(EVIDENCE / "build.json")
        for k, key, value in [
            (0, "file", ""),
            (1, "progress", 1.0),
            (2, "parent", ""),
            (2, "displacement", ""),
            (3, "relative_force_residual", 1.0),
            (4, "kind", "rejected"),
            (10, "load", ""),
            (-4, "predictor", ""),
            (-1, "ledger", ""),
            (-1, "state", ""),
            (-1, "strain", 0),
            (-1, "complete", True),
        ]:
            bad = copy.deepcopy(rows)
            bad[k][key] = value
            with self.assertRaises(ValueError):
                verify(bad, 4091, build)
        with self.assertRaises(ValueError):
            verify(rows[:-1] + [{"kind": "accepted"}, rows[-1]], 4091, build)
        with self.assertRaises(ValueError):
            verify(
                rows, 4091, build | {"binary": load(ARCHIVE / "build.json")["binary"]}
            )
