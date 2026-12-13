"""Checks for the two load-matched 4,800-cell snapshots."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from align_fields import H7, settings, volume
from align_trace import CUTS, UNTIMED, check, read_events, target
from experiment import HERE
from span_fields import MATERIAL


def field(value, label):
    return {"last_return": label, **{name: value for name in MATERIAL}}


class Aligned(unittest.TestCase):
    def history(self):
        row = {
            "stage_index": 0,
            "stage": "geostatic_equilibration",
            "progress": target(5),
            "linear_solve": None,
        }
        return [
            {**row, "kind": "attempt_started"},
            {
                **row,
                "kind": "linear_solved",
                "linear_solve": {
                    "elapsed_seconds": 0.12,
                    "true_relative_residual": 1e-11,
                    "iterations": 123,
                },
            },
            {
                **row,
                "kind": "accepted",
                "relative_force_residual": 1e-9,
                "newton_iteration": 1,
            },
        ]

    def test_comparison_excludes_only_wall_time(self):
        original = self.history()
        probe = copy.deepcopy(original)
        probe[1]["linear_solve"]["elapsed_seconds"] = 2.0
        result = check(5, original, probe)
        self.assertEqual(result["linear"], 123)
        self.assertEqual(original[1]["linear_solve"]["elapsed_seconds"], 0.12)
        for key, value in (("true_relative_residual", 1e-12), ("iterations", 122)):
            bad = copy.deepcopy(probe)
            bad[1]["linear_solve"][key] = value
            with self.assertRaisesRegex(ValueError, "solver trace"):
                check(5, original, bad)
        for invalid in [0, 4, 6, 34]:
            with self.assertRaises(ValueError):
                target(invalid)
        with self.assertRaisesRegex(ValueError, "different load"):
            check(33, original, original)

    def test_truncation_sequence_and_job_id(self):
        job = {"job_id": "a" * 64}
        doc = [
            json.dumps(
                {
                    **job,
                    "schema": "soil-fem-stages-job-progress/1",
                    "sequence": i + 1,
                    "progress": v,
                }
            )
            for i, v in enumerate(self.history())
        ]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "events"
            path.write_text("\n".join(doc) + "\n{")
            self.assertEqual(read_events(path, job, (1, 3)), self.history())
            with self.assertRaisesRegex(ValueError, "different published"):
                read_events(path, {"job_id": "b" * 64}, (1, 3))
            path.write_text("\n".join(doc))
            with self.assertRaisesRegex(ValueError, "missing published"):
                read_events(path, job, (1, 3))
            path.write_text("\n".join(doc[::-1]) + "\n")
            with self.assertRaisesRegex(ValueError, "different published"):
                read_events(path, job, (1, 3))

    def test_weighted_mismatch_and_field_norm(self):
        a = {"material_states": [field(1.0, "elastic"), field(1.0, "elastic")]}
        b = {"material_states": [field(2.0, "shear_face"), field(1.0, "elastic")]}
        q = volume(a, b, np.array([1.0, 3.0]))
        self.assertEqual(q["return_mismatch_fraction"], 0.25)
        for row in q["fields"].values():
            self.assertEqual(row["fraction_difference_squared_at_label_change"], 1.0)
            self.assertEqual(row["relative"], 0.5)
            self.assertEqual(row["rms"], 0.5)
        with self.assertRaisesRegex(ValueError, "weights"):
            volume(a, b, np.array([-1.0, 2.0]))

    def test_settings_and_controls(self):
        a = {
            "settings": {
                "tangent_perturbation": 1e-9,
                "relative_force_tolerance": 1e-8,
                "relative_linear_tolerance": 1e-10,
            }
        }
        b = copy.deepcopy(a)
        b["settings"].update(tangent_perturbation=1e-7, geostatic_aitken=True)
        self.assertEqual(settings(a, False), settings(b, True))
        b["settings"]["relative_force_tolerance"] = 1e-7
        with self.assertRaises(ValueError):
            settings(b, True)

    def test_early_measurement(self):
        report = json.loads((HERE / "aligned-5.json").read_bytes())
        self.assertEqual(report["peer_id"], H7)
        trace = report["trace"]
        self.assertEqual(trace["progress"], 496 / 1024)
        self.assertEqual(trace["sequences"], list(CUTS[5]))
        self.assertEqual(trace["untimed_sha256"], UNTIMED[5])
        self.assertEqual(trace["events"], 21)
        self.assertEqual(report["h9"]["accepted"], 41)
        self.assertEqual(report["h7"]["accepted"], 40)
        self.assertEqual(report["last_return"]["mismatches"], 1)
        self.assertEqual(report["last_return"]["first_index"], 45255)
        self.assertEqual(report["weighted"]["volume_m3"], 220.0)
        self.assertEqual(report["fields"]["displacement_m"]["max_index"], [2253, 0])

    def test_second_measurement_at_matched_load(self):
        report = json.loads((HERE / "aligned-33.json").read_bytes())
        self.assertEqual(report["peer_id"], H7)
        self.assertEqual(report["peer_generation"], 33)
        trace = report["trace"]
        self.assertEqual(trace["progress"], 720 / 1024)
        self.assertEqual(trace["sequences"], list(CUTS[33]))
        self.assertEqual(trace["untimed_sha256"], UNTIMED[33])
        self.assertEqual(trace["events"], 19)
        for name, accepted in [("h9", 265), ("h7", 264)]:
            self.assertEqual(report[name]["accepted"], accepted)
            self.assertEqual(report[name]["rejected"], 5)
            self.assertLessEqual(report[name]["force"], 1e-8)
        labels = report["last_return"]
        self.assertEqual(labels["mismatches"], 0)
        self.assertEqual(labels["candidate"], labels["control"])
        self.assertEqual(sum(labels["control"].values()), 129600)
        self.assertEqual(report["weighted"]["return_mismatch_fraction"], 0.0)
        displacement = report["fields"]["displacement_m"]
        self.assertEqual(displacement["max_index"], [1191, 0])
        self.assertAlmostEqual(displacement["max_absolute"] * 1e9, 29.22627, places=4)


if __name__ == "__main__":
    unittest.main()
