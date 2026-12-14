import copy
import gzip
import json
import unittest

from bridge_audit import ARCHIVE
from bridge_hold import verify
from bridge_hold_record import EVIDENCE, inspect
from compare import load


class ReplayTests(unittest.TestCase):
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
