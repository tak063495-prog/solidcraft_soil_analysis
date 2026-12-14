"""Check volume-point reflection independently of a nodal symmetry test."""

import unittest

import numpy as np
from audit_level import MIRROR, PAIRED, PRISMS
from five_depth import PAGE, embedded
from reflected_points import (
    OUT,
    REVERSE_Z,
    TENSOR_SIGNS,
    discrepancy,
    flipped,
    nearest,
    paired_errors,
    read,
)


class ReflectionTests(unittest.TestCase):
    def test_full_gravity_symmetry_does_not_erase_other_errors(self):
        full = read(OUT.with_name("reflected-hold.json"))
        early = read(OUT)
        self.assertTrue(full["complete"])
        self.assertFalse(full["improvement"])
        for k in ("mirror", "paired"):
            self.assertEqual(full[k]["frames"][:3], early[k]["frames"])
            self.assertFalse(full[k]["verdict"]["maximum_displacement_error_passed"])
            self.assertEqual(full[k]["verdict"]["five_percent_verdict"], "fail")
            self.assertTrue(full[k]["verdict"]["depth_variation_passed"])
        self.assertFalse(full["common"][-1]["same_history"])
        self.assertEqual(full["common"][-1]["progress"], 1)
        end = full["paired"]["frames"][-1]
        self.assertLess(end["reflection_mm"], 1e-10)
        self.assertGreater(end["five"]["gap_mm"], 0.049)
        self.assertEqual(end["material"]["return_mismatches"], 0)
        self.assertEqual(end["material"]["plastic_points"], 51322)

    def test_permutation_and_weight_are_both_required(self):
        lower = np.arange(81).reshape(1, 27, 3) / 162
        opposite = flipped(lower).reshape(1, 9, 3, 3)[:, :, ::-1].reshape(lower.shape)
        xyz = np.concatenate((lower, opposite))
        weights = np.ones((2, 27))
        self.assertEqual(nearest(xyz)["coincident"], 27)
        self.assertEqual(paired_errors(xyz, weights)["max_position_m"], 0)
        weights[1, 3] += 1e-6
        with self.assertRaisesRegex(ValueError, "weights"):
            paired_errors(xyz, weights)
        weights.fill(1)
        xyz[1, [0, 1]] = xyz[1, [1, 0]]
        self.assertEqual(nearest(xyz)["coincident"], 27)
        with self.assertRaisesRegex(ValueError, "reflected"):
            paired_errors(xyz, weights)
        np.testing.assert_array_equal(REVERSE_Z[REVERSE_Z], np.arange(27))

    def test_only_xy_and_yz_change_sign(self):
        field = np.arange(162, dtype=float).reshape(27, 6) + 1
        tensor = np.array(
            [
                [field[:, 0], field[:, 3], field[:, 5]],
                [field[:, 3], field[:, 1], field[:, 4]],
                [field[:, 5], field[:, 4], field[:, 2]],
            ]
        ).transpose(2, 0, 1)
        reflection = np.diag([1, -1, 1])
        other = reflection @ tensor @ reflection
        packed = other[:, [0, 1, 2, 0, 1, 0], [0, 1, 2, 1, 2, 2]]
        values = np.stack((field, packed[REVERSE_Z]))
        self.assertGreater(discrepancy(values), 0)
        self.assertEqual(discrepancy(values, TENSOR_SIGNS), 0)
        values[1, 23, 1] += 0.123
        self.assertAlmostEqual(discrepancy(values, TENSOR_SIGNS), 0.123)
        values[1, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "non-finite"):
            discrepancy(values, TENSOR_SIGNS)

    def test_partial_record_agrees_with_independent_five_plane_export(self):
        report = read(OUT)
        self.assertFalse(report["complete"])
        self.assertIsNone(report["improvement"])
        self.assertEqual([r["progress"] for r in report["common"]], [0.25, 0.5, 0.75])
        self.assertTrue(all(r["same_history"] for r in report["common"]))
        a, b = report["mirror"], report["paired"]
        self.assertEqual(a["mesh_sha256"], PRISMS[MIRROR])
        self.assertEqual(b["mesh_sha256"], PRISMS[PAIRED])
        self.assertIsNone(b["verdict"])
        self.assertEqual(a["points"]["coincident"], 0)
        self.assertEqual(b["points"]["coincident"], 32400)
        self.assertLess(b["points"]["max_weight_ratio"], 1e-11)
        base = embedded(PAGE)["cases"][1]
        self.assertEqual(base["job_id"], a["job_id"])
        for old, frame, new in zip(
            base["frames"], a["frames"], b["frames"], strict=True
        ):
            self.assertIsNone(frame["material"])
            self.assertEqual(
                {k: v for k, v in old.items() if k != "meters"},
                {k: v for k, v in frame.items() if k != "material"},
            )
            self.assertEqual(frame["accepted"], new["accepted"])
            self.assertEqual(frame["rejections"], new["rejections"])
            self.assertEqual(new["material"]["return_mismatches"], 0)
            self.assertLess(new["material"]["max_stress_component_kpa"], 1e-8)
            self.assertLess(new["reflection_mm"], 1e-10)
        self.assertEqual(
            [s["material"]["plastic_points"] for s in b["frames"]], [0, 19620, 31078]
        )
        self.assertGreater(new["three"]["gap_mm"], frame["three"]["gap_mm"])
        self.assertGreater(frame["reflection_mm"], 0.0001)
