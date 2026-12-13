import copy
import math
import unittest

import numpy as np
from volume_path import (
    GRID,
    HERE,
    LEVELS,
    STAGES,
    differences,
    from_nodes,
    matched_inputs,
    read,
    sha,
)


class VolumeHistoryTests(unittest.TestCase):
    def test_rigid_motion_compression_and_shear(self):
        b = np.zeros((1, 6, 6))
        b[0, 0, [0, 3]] = [-1, 1]
        b[0, 3, [1, 4]] = [-1, 1]
        motion = np.array(
            [
                [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]],
                [[0.0, 0.0, 0.0], [-0.01, 0.0, 0.0]],
                [[0.0, 0.0, 0.0], [0.0, 0.01, 0.0]],
            ]
        )
        op = [({"b": b}, np.arange(6))]
        strain, result = from_nodes(motion, op, 0.7)
        self.assertEqual(strain[2, 0, 3], 0.01)
        self.assertEqual(result[0, 0], 0.7)
        self.assertEqual(result[2, 0], 0.7)
        self.assertAlmostEqual(result[1, 0], 1.7 * math.exp(-0.01) - 1, 15)
        motion[0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "invalid displacement"):
            from_nodes(motion, op, 0.7)

    def test_steps_across_exponent_boundary_and_invalid_values(self):
        a = np.array([[0.7], [np.nextafter(0.5, 0.0)]])
        b = np.array([[0.7], [np.nextafter(0.5, 1.0)]])
        for x, y in ((a, b), (b, a)):
            rec = differences(x, y)
            self.assertEqual(rec["max_binary64_steps"], 2)
            self.assertEqual(rec["peak_sample"], 2)
            self.assertEqual(rec["changed"], 1)
        for bad in (0.0, -0.1, np.inf, np.nan):
            b[1, 0] = bad
            with self.assertRaisesRegex(ValueError, "invalid void"):
                differences(a, b)

    def test_control_requires_identical_trajectories(self):
        prior = read(HERE / "current.json")["routes"]["original"]["levels"]["256"]
        trial = read(HERE / "reference-volume.json")["levels"]["256"]
        matched_inputs(prior, trial)
        wrong = copy.deepcopy(trial)
        wrong["fields"]["fields"]["u"]["sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "non-volume"):
            matched_inputs(prior, wrong)
        for name in ("trace_sha256", "input_sha256", "dissipation_sha256"):
            with self.assertRaisesRegex(ValueError, "trial history"):
                matched_inputs(prior, {**trial, name: "0" * 64})

    def check_profile(self, frames):
        self.assertEqual(list(frames), list(STAGES))
        for rec in frames.values():
            for key in ("from_reported_strain", "from_total_displacement"):
                row = rec[key]
                self.assertEqual(row["components"], GRID * 324)
                self.assertLessEqual(row["max_binary64_steps"], 1)
                self.assertLessEqual(row["max_absolute"], math.ulp(0.7))

    def test_matched_experiment_separates_roundoff_from_contact_changes(self):
        s = read(HERE / "volume-matched.json")
        self.assertEqual(s["incremental_sha256"], sha(HERE / "current.json"))
        self.assertEqual(s["seed_sha256"], sha(HERE / "reference-volume.json"))
        for n, peak in zip(LEVELS, (1738, 3774, 6165), strict=True):
            data = s["levels"][str(n)]
            self.check_profile(data["seed"])
            self.assertEqual(
                data["incremental"]["return"]["from_total_displacement"][
                    "max_binary64_steps"
                ],
                peak,
            )
            for stage in STAGES:
                key = "max_strain_component_difference"
                self.assertEqual(
                    data["incremental"][stage][key], data["seed"][stage][key]
                )

    def test_paths_with_reload_refinement(self):
        for route, ref in (
            ("original", "reload.json"),
            ("alternate", "reload-pair.json"),
            ("reduced", "boundary-comparison.json"),
            ("recontact", "recontact-floor.json"),
            ("paired", "paired-floor.json"),
            ("loading", "loading-floor.json"),
            ("closing", "closing-refinement.json"),
        ):
            result = read(HERE / f"volume-path-{route}.json")
            self.assertEqual(result["route"], route)
            self.assertEqual(result["source_sha256"], sha(HERE / ref))
            for n in LEVELS:
                self.check_profile(result["levels"][str(n)])
