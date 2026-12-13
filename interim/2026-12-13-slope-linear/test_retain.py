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
from retain_current import MODES, VERSION, driver
from retain_current_audit import compare as compare_current
from retain_curve import cutback, render
from retain_next import compare as compare_next

HERE = Path(__file__).resolve().parent
DIR = HERE / "retain-evidence"
NEXT = HERE / "retain-next-evidence"
CURRENT = HERE / "retain-current-evidence"


def archived(folder, name):
    return [
        json.loads(line)
        for line in gzip.decompress(
            (folder / (name + ".jsonl.gz")).read_bytes()
        ).splitlines()
    ]


class Retain(unittest.TestCase):
    def test_current_build_settings_and_measured_interval(self):
        logs = {m: archived(CURRENT, m) for m in MODES}
        meta = load(CURRENT / "build.json")
        saved = load(CURRENT / "summary.json")
        self.assertEqual(meta["checkpoint"], NEXT_DIGEST)
        self.assertEqual(meta["revision"], VERSION)
        self.assertEqual(
            meta["files"]["src/stages/trial.rs"], hashlib.sha256(driver()).hexdigest()
        )
        fields = saved.pop("fields")
        self.assertEqual(fields["points"], 129600)
        self.assertEqual(fields["last_return"]["mismatches"], 0)
        self.assertEqual(compare_current(logs, meta["binary"]), saved)
        self.assertTrue(saved["matched"] and all(saved[m]["direct"] for m in MODES))
        self.assertEqual(saved["control"]["trials"][0]["linear"], 29183)
        self.assertEqual(saved["retain"]["trials"][0]["linear"], 7912)
        self.assertEqual(saved["retain"]["retained"], 3)
        self.assertEqual(saved["control"]["resets"], 5)

    def test_current_comparison_rejects_mixed_build_or_parent_and_changed_solve(self):
        logs = {m: archived(CURRENT, m) for m in MODES}
        binary = logs["retain"][0]["binary"]
        for k in ("binary", "parent", "result"):
            trial = copy.deepcopy(logs)
            trial["control"][0][k] = "0" * 64
            with self.assertRaisesRegex(ValueError, "different input"):
                compare_current(trial, binary)
        other = copy.deepcopy(logs)
        other["retain"][0]["settings"].pop("geostatic_retain_iterate")
        with self.assertRaisesRegex(ValueError, "different input"):
            compare_current(other, binary)
        logs["control"][3]["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "different path"):
            compare_current(logs, binary)

    def test_cutback_cost_and_plot(self):
        self.assertEqual((NEXT / "force.svg").read_bytes(), render(NEXT))
        records = archived(NEXT, "halves")
        self.assertEqual(sum(row["linear"] for row in cutback(records)), 46671)
        with self.assertRaises(ValueError):
            cutback(records[:-1])

    def test_independent_next_trial(self):
        reference = archived(NEXT, "reference")
        trial = archived(NEXT, "candidate")
        current = compare_next(reference, trial)
        self.assertEqual(current, load(NEXT / "summary.json"))
        self.assertEqual(current["baseline"]["verdict"], "newton")
        self.assertEqual(current["baseline"]["linear"], 39517)
        self.assertTrue(current["accepted_full_increment"])
        self.assertEqual(len(current["candidate"]), 1)
        self.assertEqual(current["candidate"][0]["newton"], 17)
        self.assertEqual(current["candidate"][0]["linear"], 19898)
        self.assertEqual(current["retained"], 6)
        meta = load(NEXT / "build.json")
        self.assertEqual(meta["binary"], trial[0]["binary"])
        self.assertEqual(meta["files"]["src/stages.rs"], PATCHED)
        self.assertEqual(
            meta["files"]["src/stages/trial.rs"], hashlib.sha256(entry(20)).hexdigest()
        )
        self.assertEqual(trial[0]["settings"], self.trial[0]["settings"])
        self.assertNotEqual(trial[0]["parent"], self.trial[-1]["state"])
        for field, value in (
            ("relative_force_tolerance", 1e-7),
            ("maximum_newton_iterations", 40),
        ):
            changed = copy.deepcopy(trial)
            changed[0]["settings"][field] = value
            with self.assertRaisesRegex(ValueError, "unexpected settings"):
                compare_next(reference, changed)
        changed = copy.deepcopy(trial)
        changed[0]["result"] = DIGEST
        with self.assertRaisesRegex(ValueError, "wrong probe"):
            compare_next(reference, changed)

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
