"""Checks for the full-width comparison of corresponding quadrature points."""

import copy
import unittest

import numpy as np
from audit_level import HERE, sha
from full_material import compare, match
from secant_path import read


def fields():
    shape = (6, 27)
    return {
        "u": np.zeros((10, 3)),
        "eq": np.zeros(shape),
        "work": np.zeros(shape),
        "s": np.zeros((*shape, 6)),
        "p": np.zeros((*shape, 6)),
        "branch": np.full(shape, "elastic", object),
    }


class MaterialTests(unittest.TestCase):
    def test_opposite_changes_in_matching_prisms_do_not_cancel(self):
        a, b = fields(), fields()
        a["work"][0, 0] = 2
        b["work"][3, 0] = 1
        a["s"][4, 8, 3] = -3
        a["eq"][4, 8] = 0.1
        b["eq"][4, 7] = 0.2
        b["branch"][5, 0] = "plastic"
        weights = np.ones((6, 27))
        weights[3, 0] = 2
        xyz = np.zeros((6, 27, 3))
        xyz[4, 8] = [1, 0.8, 4]
        data = compare(a, b, xyz, weights)
        self.assertEqual(data["work_signed_difference_kn_m"], 0)
        self.assertEqual(data["work_absolute_difference_kn_m"], 4)
        self.assertEqual(
            data["top_prisms_by_absolute_work_difference"], [{"id": 1, "kn_m": 4}]
        )
        self.assertEqual(data["top_share"], 1)
        self.assertEqual(data["volume_fraction_changed"], 2 / 163)
        self.assertEqual(data["return_mismatches"], 1)
        self.assertEqual(data["peaks"]["s"]["component_index"], 3)
        self.assertEqual(data["peaks"]["s"]["xyz_m"], [1, 0.8, 4])
        self.assertEqual(data["peaks"]["s"]["absolute_difference"], 3)
        self.assertIsNone(compare(a, a, xyz, weights)["top_share"])
        weights[0, 1] = 0
        with self.assertRaisesRegex(ValueError, "quadrature"):
            compare(a, b, xyz, weights)

    def test_wrong_load_wrong_half_and_different_history_are_rejected(self):
        a = read(HERE / "fine-full-8.json")
        path = HERE / "fine-half-8.json"
        b = read(path)
        match(a, b, path)
        with self.assertRaisesRegex(ValueError, "different reflection"):
            match(a, b, HERE / "fine-half-7.json")
        for k in ("progress", "accepted", "rejected"):
            changed = copy.deepcopy(b)
            changed["front"][k] = 0.75 if k == "progress" else []
            with self.assertRaisesRegex(ValueError, "different reflection"):
                match(a, changed, path)

    def test_retained_histories_distinguish_mirror_symmetry_from_load_match(self):
        for i, count in [(7, 0), (8, 190)]:
            p = HERE / f"fine-full-{i}.json"
            d = read(p.with_suffix(".material.json"))
            self.assertEqual(d["full_audit_sha256"], sha(p))
            self.assertEqual(d["half_audit_sha256"], sha(HERE / f"fine-half-{i}.json"))
            self.assertEqual(d["integration_points"], 259200)
            self.assertEqual(d["mirror_in_full"]["return_mismatches"], 0)
            self.assertIsNone(d["benchmark_verdict"])
            diff = d["against_reflection"]
            self.assertEqual(diff["return_mismatches"], count)
            self.assertEqual(
                diff["peaks"]["s"]["absolute_difference"],
                diff["max_stress_component_kpa"],
            )
            self.assertLessEqual(
                abs(diff["work_signed_difference_kn_m"]),
                diff["work_absolute_difference_kn_m"],
            )
            self.assertAlmostEqual(
                sum(r["kn_m"] for r in diff["top_prisms_by_absolute_work_difference"])
                / diff["work_absolute_difference_kn_m"],
                diff["top_share"],
            )
        self.assertEqual(
            (diff["positive_only_full"], diff["positive_only_reflected"]), (4, 2)
        )
        self.assertEqual(diff["peaks"]["s"]["element_index"], 1766)
        self.assertEqual(diff["peaks"]["s"]["local_index"], 11)
        self.assertAlmostEqual(
            diff["work_absolute_difference_kn_m"], 0.000730710616, places=12
        )
