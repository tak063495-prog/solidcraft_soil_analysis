"""The pressure comparison uses the same XY locations at three fitted levels."""

import math
import unittest
from copy import deepcopy

from scripts.check_trial_profile import quantities
from scripts.trial_pressure import NAMES, settlement_profile


class PressureProfile(unittest.TestCase):
    def setUp(self):
        self.mesh = {
            "nodes": [[x, y, z] for z in (0, 0.5, 1) for y in (0, 1) for x in (0, 1)],
            "node_sets": {"top": [9, 8, 11, 10]},
        }
        self.reference = [[0, 0, -0.002] for _ in range(12)]
        self.result = {
            "reference_displacement_m": self.reference,
            "frames": [
                {
                    "name": name,
                    "state": {
                        "displacement_m": [
                            [0, 0, -0.002 - i * factor] for i in range(12)
                        ]
                    },
                }
                for factor, name in zip((0, 0.001, 0.0002), NAMES, strict=True)
            ],
        }

    def test_reference_and_sign(self):
        profile = settlement_profile(self.result, self.mesh)
        self.assertEqual(len(profile), 2)
        for i in range(12):
            self.assertAlmostEqual(profile[0][i], i)
            self.assertAlmostEqual(profile[1][i], i / 5)
        for name, scale in (("loaded", 1), ("remaining", 0.2), ("rebound", 0.8)):
            for p, corner in (("mean", 1.5), ("0", 0), ("3", 3)):
                values = quantities({"profile_mm": profile}, name, p)
                for v, t in zip(
                    values, [8 + corner, 4 + corner, corner, 4, 4], strict=True
                ):
                    self.assertAlmostEqual(v, t * scale)

    def test_wrong_xy_mapping_or_levels(self):
        for i in range(3):
            mesh = deepcopy(self.mesh)
            mesh["nodes"][4][i] += 0.125
            with self.assertRaisesRegex(ValueError, "geometry"):
                settlement_profile(self.result, mesh)
        self.mesh["node_sets"]["top"] = [0, 1, 2, 3]
        with self.assertRaisesRegex(ValueError, "geometry"):
            settlement_profile(self.result, self.mesh)

    def test_fields_fail_closed(self):
        for v in ([0, 0], [0, 0, math.nan], [0, 0, True], [0, 0, math.inf]):
            self.result["frames"][2]["state"]["displacement_m"][7] = v
            with self.assertRaisesRegex(ValueError, "vertical"):
                settlement_profile(self.result, self.mesh)
        self.reference[0][2] = 0
        with self.assertRaisesRegex(ValueError, "reference"):
            settlement_profile(self.result, self.mesh)
