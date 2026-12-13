"""The single-increment diagnostic must reproduce the original rejection before comparison."""

import gzip
import json
import unittest

from compare import load
from experiment import HERE
from stall import MODES
from stall_audit import compare


class StallTest(unittest.TestCase):
    def setUp(self):
        d = HERE / "stall-evidence"
        self.summary = load(d / "summary.json")
        self.logs = {
            m: [
                json.loads(row)
                for row in gzip.decompress(
                    (d / (m + ".jsonl.gz")).read_bytes()
                ).splitlines()
            ]
            for m in MODES
        }
        self.binary = load(d / "build.json")["binary"]
        self.last = self.logs["original"][1:-1]
        self.settings = self.logs["original"][0]["settings"]

    def replay(self):
        return compare(self.logs, self.binary, self.settings, self.last)

    def test_results(self):
        reports = self.replay()
        self.assertEqual(reports, self.summary["reports"])
        self.assertEqual(
            [reports[k]["linear"] for k in MODES], [3000, 5542, 4818, 3620]
        )
        self.assertEqual(
            [reports[k]["verdict"] for k in MODES], ["gmres", "ok", "ok", "ok"]
        )
        self.assertEqual(set(self.summary["fields"]), {"rcm_cm", "rcm_long", "cm_long"})
        for pair in self.summary["fields"].values():
            self.assertEqual(pair["last_return"]["mismatches"], 0)
            for field in (
                "effective_stress_compression_positive_kpa",
                "displacement_m",
                "equivalent_plastic_strain",
            ):
                self.assertLess(pair["fields"][field]["relative_norm"], 3e-14)

    def test_replay_and_rollback(self):
        self.logs["original"][-1]["state"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "rollback"):
            self.replay()
        with self.assertRaisesRegex(ValueError, "not reproduced"):
            compare(self.logs, self.binary, self.settings, self.last[:-1])

    def test_same_input_and_controls(self):
        self.logs["cm"][2]["relative_force_residual"] = 1e-10
        with self.assertRaisesRegex(ValueError, "first linearization"):
            self.replay()
        self.logs["rcm"][0]["settings"]["relative_linear_tolerance"] = 1e-8
        with self.assertRaisesRegex(ValueError, "settings"):
            self.replay()

    def test_wrong_terminal_force(self):
        self.logs["long"][-1]["force"] = 0
        with self.assertRaisesRegex(ValueError, "outcome"):
            self.replay()
