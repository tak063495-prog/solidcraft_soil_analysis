"""Compare the reflected fine slab with the static full-width elastic control."""

import hashlib
import unittest

import numpy as np
from audit_level import HERE
from fine_check import positions, spread
from fine_half import FINE_MESH, encode, geometry
from secant_path import read


class FineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.small, cls.full = geometry()
        cls.report = read(HERE / "fine-half-1.json")

    def test_elastic_quarter_matches_full_control_on_and_outside_reference(self):
        d = self.report
        self.assertEqual(hashlib.sha256(encode(self.small)).hexdigest(), FINE_MESH)
        self.assertEqual(
            hashlib.sha256(encode(self.full)).hexdigest(), d["reflected_mesh_sha256"]
        )
        self.assertFalse(d["independent_full_width_solve"])
        self.assertIsNone(d["benchmark_verdict"])
        self.assertIsNone(d["reflected_diagnostic_only"])
        self.assertEqual(d["front"]["progress"], 0.25)
        for v, weight in (
            (d["front"]["measured"], -550),
            (d["reflected_assembly"], -1100),
        ):
            self.assertLess(v["max_normalized_yield"], 0)
            self.assertLess(v["relative_force"], 1e-8)
            self.assertAlmostEqual(v["vertical_kn"], weight)
        archive = HERE.parent / "2026-12-13-slope-linear" / "depth-mirror.json"
        control = read(archive)["levels"]["2"]["mirror"]
        for k in ("reference_three", "reference_five", "all_five"):
            self.assertAlmostEqual(d[k]["gap_mm"] * 4, control[k + "_mm"], delta=1e-10)
        self.assertEqual(d["reference_three"]["reference_node"], 659)
        self.assertIsNone(d["all_five"]["reference_node"])
        self.assertEqual(d["all_five"]["xz_m"], control["all_five_xz_m"])
        a = np.array(d["node_102_xz_mm"])
        self.assertAlmostEqual(
            4 * np.linalg.norm(a[2] - a[0]), control["node_102_three_mm"], delta=1e-10
        )

    def test_second_generation_preserves_loaded_history_without_scoring(self):
        row = read(HERE / "fine-half-2.json")
        self.assertEqual(row["job_id"], self.report["job_id"])
        self.assertEqual(row["front"]["accepted"][:8], self.report["front"]["accepted"])
        self.assertEqual(len(row["front"]["accepted"]), 16)
        self.assertEqual(row["front"]["progress"], 0.5)
        self.assertAlmostEqual(row["reflected_assembly"]["vertical_kn"], -2200)
        self.assertTrue(row["reflected_assembly"]["force_passed"])
        self.assertEqual(row["reference_three"]["reference_node"], 138)
        self.assertGreater(row["all_five"]["gap_mm"], row["reference_five"]["gap_mm"])
        self.assertIsNone(row["reflected_diagnostic_only"])
        self.assertIsNone(row["benchmark_verdict"])

    def test_interior_displacement_is_kept_distinct_from_official_planes(self):
        _, grid, sites, _ = positions(self.full)
        u = np.zeros((16605, 3))
        u[grid[1, sites[0]], 0] = 0.001
        with self.assertRaisesRegex(ValueError, "reflected field"):
            spread(self.full, u)
        u[grid[3, sites[0]], 0] = 0.001
        result = spread(self.full, u)
        self.assertEqual(result["reference_three"]["gap_mm"], 0)
        self.assertEqual(result["reference_five"]["gap_mm"], 1)
        self.assertIsNone(result["reflected_diagnostic_only"])
        u[grid[2, sites[1]], 0] = 0.00001
        self.assertFalse(
            spread(self.full, u, True)["reflected_diagnostic_only"][
                "maximum_displacement_error_passed"
            ]
        )
