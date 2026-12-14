"""Residual reconstruction and sign conventions for half-width diagnostics."""

import copy
import unittest

import numpy as np
from audit_level import GEOMETRY, PAIRED, PRISMS, slope_mesh
from capture_depth import HALF_MESH
from griffiths_half import slab
from half_force import Assembly, compliance, delta, reflect
from half_path import OUT, compare, read
from retain import check_stages


class HalfPathTests(unittest.TestCase):
    def test_full_reassembly_and_separate_linear_cost(self):
        end = read(OUT.with_name("half-hold.json"))
        early = read(OUT)
        cost = read(OUT.with_name("half-cost.json"))
        self.assertIsNone(end["benchmark_verdict"])
        for name, count in (("half", 1200), ("paired", 2400)):
            self.assertEqual(early[name]["frames"], end[name]["frames"][:4])
            check_stages(end[name]["audit"], count)
            work = cost[name]
            row = end[name]["frames"][-1]
            self.assertEqual(row["progress"], 1)
            self.assertEqual(row["source"]["progress_sha256"], work["progress_sha256"])
            self.assertEqual(row["accepted_gmres"], work["accepted"]["iterations"])
            for k in ("seconds", "iterations", "solves"):
                self.assertAlmostEqual(
                    work["accepted"][k] + work["rejected"][k], work["total"][k]
                )
        self.assertFalse(end["common"][-1]["same_history"])
        self.assertEqual(end["common"][-1]["return_mismatches"], 662)
        self.assertTrue(
            end["half"]["frames"][-1]["full_width_from_half"]["force_passed"]
        )

    def test_reflection_reorders_gauss_points_and_shear_components(self):
        fields = {
            "u": np.array([[1, 0, 3], [10, 0, 4]]),
            "s": np.arange(162).reshape(1, 27, 6) + 1,
            "p": np.ones((1, 27, 6)),
            "branch": np.array([["elastic"] * 26 + ["mixed"]], object),
            "eq": np.arange(27).reshape(1, 27),
            "work": np.ones((1, 27)),
        }
        pair = np.array([[0, 1], [2, 1]])
        out = reflect(fields, pair)
        np.testing.assert_array_equal(out["s"][1, 2], [1, 2, 3, -4, -5, 6])
        np.testing.assert_array_equal(out["p"][1, 2], [1, 1, 1, -1, -1, 1])
        np.testing.assert_array_equal(out["u"][:, 0], [1, 10, 1])
        self.assertEqual(out["branch"][1, 24], "mixed")
        self.assertEqual(out["eq"][1, 0], 2)
        altered = copy.deepcopy(out)
        altered["branch"][1, 24] = "elastic"
        altered["u"][2, 0] += 1
        v = delta(out, altered)
        self.assertEqual(v["max_displacement_mm"], 1000)
        self.assertEqual(v["return_mismatches"], 1)
        self.assertEqual(v["max_stress_component_kpa"], 0)
        fields["u"][0, 1] = 1
        with self.assertRaisesRegex(ValueError, "transverse"):
            reflect(fields, pair)

    def test_constitutive_and_gravity_checks_are_independent(self):
        mat = {
            "young_kpa": 100000,
            "poisson": 0.3,
            "cohesion_kpa": 7.4,
            "friction_deg": 15,
            "dilation_deg": 0,
            "flow": "non_associated",
            "tension_cutoff_kpa": None,
        }
        eps = compliance(np.array([[100.0, 0, 0, 100, 0, 0]]), mat)
        np.testing.assert_allclose(eps[0], [0.001, -0.0003, -0.0003, 0.0026, 0, 0])
        mesh = slab(slope_mesh(read(GEOMETRY), 1)[0])
        model = Assembly(
            mesh,
            {
                "materials": [{"id": 1, "unit_weight_kn_m3": 20, "mohr_coulomb": mat}],
                "initialization": {"water_level_m": None},
            },
        )
        field = {
            "u": np.zeros((2583, 3)),
            "s": np.zeros((1200, 27, 6)),
            "p": np.zeros((1200, 27, 6)),
        }
        metrics = model.equilibrium(field, 0.5)
        self.assertAlmostEqual(metrics["vertical_kn"], -1100.0, places=10)
        self.assertFalse(metrics["force_passed"])
        field["p"][30, 12, 2] = 0.001
        with self.assertRaisesRegex(ValueError, "inconsistent stress"):
            model.equilibrium(field, 0.5)

    def test_saved_gravity_checkpoints_cover_distinct_cutbacks(self):
        report = read(OUT)
        self.assertIsNone(report["benchmark_verdict"])
        a, b = report["half"], report["paired"]
        self.assertEqual(a["mesh_sha256"], HALF_MESH)
        self.assertEqual(b["mesh_sha256"], PRISMS[PAIRED])
        for part in a, b:
            self.assertIsNone(part["audit"])
            for f in part["frames"]:
                self.assertLessEqual(f["measured"]["relative_force"], 1e-8)
                self.assertLessEqual(f["measured"]["max_strain_error"], 1e-11)
        for f in a["frames"]:
            recon = f["full_width_from_half"]
            self.assertTrue(recon["force_passed"])
            self.assertAlmostEqual(
                recon["vertical_kn"], -4400 * f["progress"], places=9
            )
            self.assertLessEqual(
                recon["central_rows_over_load"], recon["relative_force"]
            )
        self.assertEqual(a["frames"][-1]["progress"], 0.96875)
        self.assertEqual(b["frames"][-1]["progress"], 0.953125)
        self.assertEqual([p["progress"] for p in report["common"]], [0.25, 0.5, 0.75])
        for p in report["common"]:
            self.assertTrue(p["same_history"])
            self.assertEqual(p["return_mismatches"], 0)
            self.assertLess(p["max_displacement_mm"], 1e-8)
        with self.assertRaisesRegex(ValueError, "no shared"):
            compare(
                {"frames": [a["frames"][-1]]}, [], {"frames": [b["frames"][-1]]}, []
            )

    def test_stage_check_requires_actual_front_element_count(self):
        from audit_level import HERE, MIRROR

        data = read(HERE / MIRROR / "independent.json")
        check_stages(data, 2400)
        with self.assertRaisesRegex(ValueError, "disagree"):
            check_stages(data, 1200)
