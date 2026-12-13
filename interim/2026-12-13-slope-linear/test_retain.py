"""Audit the accepted interval and the partition transitions in its public logs."""

import copy
import gzip
import hashlib
import json
import unittest
from pathlib import Path

from compare import load
from retain import DIGEST, NEXT_DIGEST, PATCHED, REVISION, entry
from retain_audit import CROSSING, compare, separate

HERE = Path(__file__).resolve().parent
DIR = HERE / "retain-evidence"


def archived(folder, name):
    return [
        json.loads(line)
        for line in gzip.decompress(
            (folder / (name + ".jsonl.gz")).read_bytes()
        ).splitlines()
    ]


class Retain(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = archived(DIR, "reference")
        cls.trial = archived(DIR, "candidate")
        cls.summary = load(DIR / "summary.json")

    def test_sources_match_the_recorded_comparison(self):
        build = load(DIR / "build.json")
        self.assertEqual(build["binary"], self.trial[0]["binary"])
        self.assertEqual(build["checkpoint"], DIGEST)
        self.assertEqual(build["revision"], REVISION)
        self.assertEqual(build["files"]["src/stages.rs"], PATCHED)
        self.assertEqual(
            build["files"]["src/stages/trial.rs"], hashlib.sha256(entry(19)).hexdigest()
        )
        self.assertEqual(load(DIR / "target.json")["checkpoint_sha256"], NEXT_DIGEST)
        self.assertIn(NEXT_DIGEST.encode(), entry(20))
        self.assertNotIn(DIGEST.encode(), entry(20))
        self.assertIn(b"Some(old), Some(1)", entry(20))
        with self.assertRaises(ValueError):
            entry(21)

    def test_actual_records(self):
        summary = compare(self.reference, self.trial)
        self.assertEqual(
            summary, {k: v for k, v in self.summary.items() if k != "fields"}
        )
        crossing = summary["crossing"]
        self.assertEqual(crossing["target"], CROSSING)
        self.assertEqual((crossing["newton"], crossing["linear"]), (24, 22518))
        self.assertEqual(sum(r["linear"] for r in summary["reference"]), 140394)
        self.assertGreater(summary["retained"], 0)
        self.assertEqual(summary["matched"], "fields" in self.summary)
        if summary["matched"]:
            data = self.summary["fields"]
            self.assertEqual(data["points"], 129600)
            self.assertEqual(data["nodes"], 9963)
            self.assertEqual(data["fields"]["applied_nodal_load_kn"]["max_absolute"], 0)
            self.assertEqual(
                sum(data["last_return"]["changes"].values()),
                data["last_return"]["mismatches"],
            )

    def test_preserves_preceding_solve_and_checks_transition(self):
        altered = copy.deepcopy(self.reference)
        solve = next(e for e in altered if e["kind"] == "linear_solved")
        solve["linear_solve"]["elapsed_seconds"] += 10
        self.assertEqual(
            compare(altered, self.trial), compare(self.reference, self.trial)
        )
        solve["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "different path"):
            compare(altered, self.trial)
        for key, value in (
            ("maximum_proposed", 0),
            ("previous_relative", -1.0),
            ("iteration", 42),
        ):
            events = copy.deepcopy(self.trial[1:-1])
            restart = next(e for e in events if e["kind"] == "partition_restart")
            restart[key] = value
            with self.assertRaisesRegex(ValueError, "inconsistent partition"):
                separate(events, self.reference)

    def test_reject_changed_limit_or_verdict(self):
        events = copy.deepcopy(self.trial)
        events[0]["settings"]["relative_force_tolerance"] = 1e-7
        with self.assertRaisesRegex(ValueError, "unexpected settings"):
            compare(self.reference, events)
        events = copy.deepcopy(self.trial)
        events[-1]["accepted"] += 1
        with self.assertRaisesRegex(ValueError, "wrong outcome"):
            compare(self.reference, events)
        events = copy.deepcopy(self.trial)
        final = next(e for e in events if e["kind"] == "accepted")
        final["relative_force_residual"] = 0.01
        with self.assertRaises(ValueError):
            compare(self.reference, events)
