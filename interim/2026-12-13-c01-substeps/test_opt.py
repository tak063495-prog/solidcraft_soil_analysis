"""Check the retained N16 comparison, including unfavorable differences."""

import copy
import unittest

from opt_audit import stable
from opt_distances import check_inputs
from opt_in import PATCH, TEST, demo
from uniform import HERE, LEVELS, path_case, read, sha


class SeparateCLI(unittest.TestCase):
    def test_inputs(self):
        on = demo(True)
        path = on["joint_system"]["global_step_control"]["path_error"]
        self.assertIs(path.pop("predict_reclosure"), True)
        self.assertEqual(on, demo(False))
        for n in LEVELS:
            ref = path_case("original", n, refine_local=True)
            check_inputs(ref)
            ref["stages"][1]["target_factor"] = 0.8
            with self.assertRaisesRegex(ValueError, "other changes"):
                check_inputs(ref)

    def test_only_clock_and_build_are_excluded(self):
        baseline = {
            "provenance": {"solver_binary_sha256": "a", "mesh_sha256": "a"},
            "attempts": [{"elapsed_seconds": 0.1, "accepted": True}],
        }
        other = copy.deepcopy(baseline)
        other["provenance"]["solver_binary_sha256"] = "b"
        other["attempts"][0]["elapsed_seconds"] = 0.2
        self.assertEqual(stable(baseline), stable(other))
        other["attempts"][0]["accepted"] = False
        self.assertNotEqual(stable(baseline), stable(other))
        other["attempts"][0]["accepted"] = True
        other["provenance"]["mesh_sha256"] = "b"
        self.assertNotEqual(stable(baseline), stable(other))

    def test_compatibility_and_more_retries(self):
        record = read(HERE / "opt-comparison.json")
        prod = read(HERE.with_name("2026-12-13-regression") / "final-receipt.json")
        self.assertEqual(record["patch_sha256"], sha(PATCH))
        self.assertEqual(record["test_sha256"], sha(TEST))
        a, b, c = [record["jobs"][k] for k in ("prod", "off", "on")]
        self.assertEqual(a["solver_sha256"], prod["release_sha256"])
        self.assertEqual(b["solver_sha256"], c["solver_sha256"])
        self.assertNotEqual(a["solver_sha256"], b["solver_sha256"])
        self.assertEqual(a["input_sha256"], b["input_sha256"])
        self.assertEqual(a["stable_sha256"], b["stable_sha256"])
        self.assertEqual(a["by_stage"], b["by_stage"])
        self.assertEqual((b["accepted"], b["attempts"]), (394, 748))
        self.assertEqual((c["accepted"], c["attempts"]), (468, 951))
        for job in (a, b, c):
            self.assertLessEqual(job["max_independent_force"], 1e-10)
            self.assertLessEqual(job["max_internal_force"], 1e-10)
            for stage in ("recontact", "return"):
                counts = job["by_stage"][stage]
                self.assertEqual(counts["accepted_closings"], 32)
                self.assertGreater(counts["retried_closings"], 0)
        for stage, delta in record["stage_differences"].items():
            self.assertEqual(delta["different_status"], 0)
            if stage in ("initial_equilibrated", "shear", "open"):
                self.assertFalse(any(delta.values()))
            else:
                self.assertGreater(delta["plastic_slip_m"], 1.3e-5)

    def test_six_finite_comparators(self):
        record = read(HERE / "opt-distances.json")
        self.assertEqual(record["receipt_sha256"], sha(HERE / "opt-comparison.json"))
        for k, name in (("prior", "refined"), ("current", "current")):
            comp = record["comparisons"][k]
            self.assertEqual(comp["reference_sha256"], sha(HERE / (name + ".json")))
            self.assertEqual(set(comp["levels"]), {str(n) for n in LEVELS})
            for level in comp["levels"].values():
                for field, v in level.items():
                    for row in v.values():
                        self.assertEqual(len(row["by_stage"]), 7)
                        self.assertEqual(max(row["by_stage"].values()), row["peak"])
                        self.assertLessEqual(row["rms"], row["peak"])
                    if field == "u":
                        self.assertEqual(v["on"]["peak"], v["off"]["peak"])
                        self.assertGreater(v["on"]["rms"], v["off"]["rms"])
                    if field == "plastic_slip":
                        self.assertLess(v["on"]["peak"], 2.4e-7)
                        self.assertGreater(v["off"]["peak"], 1.3e-5)
                    if field == "accumulated":
                        self.assertLess(v["on"]["peak"], 4e-7)
                        self.assertGreater(v["off"]["peak"], 1.5e-5)
