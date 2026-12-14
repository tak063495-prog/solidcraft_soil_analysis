"""Check half-width mesh and elastic symmetry using the actual slope geometry."""

import copy
import unittest

import numpy as np
from half_elastic import (
    GEOMETRY,
    OUT,
    check,
    correspondence,
    load,
    reflect_upper,
    slab,
    slope_mesh,
    study,
)


class HalfTests(unittest.TestCase):
    def test_quarter_control_bound_to_the_elastic_generation(self):
        from quarter_elastic import OUT as comparison_path
        from quarter_elastic import PREVIOUS

        record = load(comparison_path)
        saved = load(PREVIOUS / "fine-half-1.json")
        self.assertEqual(
            record["checkpoint_sha256"], saved["front"]["source"]["checkpoint_sha256"]
        )
        self.assertEqual(record["progress"], 0.25)
        self.assertIsNone(record["benchmark_verdict"])
        self.assertLess(record["max_change_m"], 1e-10)
        self.assertLess(record["relative_l2"], 1e-8)
        control = load(OUT)["levels"][1]
        self.assertEqual(record["nodes"], control["full_nodes"])
        self.assertAlmostEqual(
            record["elastic_control"]["work_kn_m"] * 16,
            control["full"]["work_kn_m"],
            places=10,
        )

    @classmethod
    def setUpClass(cls):
        geo = load(GEOMETRY)
        cls.base = slope_mesh(geo, 1)[0]
        cls.single = slab(cls.base)
        cls.layers = slope_mesh(geo, 1, 2)[0]
        cls.paired = reflect_upper(cls.layers, pair_quadrature=True)

    def test_front_half_has_distinct_nodes_and_same_material(self):
        a, b = correspondence(self.single, self.paired)
        self.assertEqual(len(a), 2583)
        self.assertEqual((a == b).sum(), 861)
        self.assertAlmostEqual(self.base["regions"][0]["volume_m3"], 220, places=11)
        self.assertEqual(
            self.single["regions"][0]["volume_m3"] * 2,
            self.base["regions"][0]["volume_m3"],
        )
        self.assertEqual(set(np.array(self.single["nodes"])[:, 1]), {0.0, 0.25, 0.5})
        with self.assertRaisesRegex(ValueError, "full-width"):
            slab(self.single)
        with self.assertRaisesRegex(ValueError, "depth planes"):
            slab(self.layers)
        with self.assertRaisesRegex(ValueError, "element order"):
            correspondence(self.single, reflect_upper(self.layers))

    def test_must_match_material_supports_and_local_order(self):
        for change, error in (
            ("patch", "material"),
            ("restraint", "constraints"),
            ("midside", "element order"),
        ):
            bad = copy.deepcopy(self.single)
            if change == "patch":
                bad["material_ids"][0] = 2
            elif change == "restraint":
                bad["node_sets"]["fixed_x"].pop()
            else:
                bad["tetrahedra10"][0][4] = 0
            with self.assertRaisesRegex(ValueError, error):
                correspondence(bad, self.paired)

    def test_both_elastic_scales_keep_the_same_work_and_field(self):
        data = load(OUT)
        self.assertIsNone(data["plastic_verdict"])
        for i, level in enumerate(data["levels"], 1):
            self.assertAlmostEqual(
                level["full"]["work_kn_m"], 2 * level["front"]["work_kn_m"], places=10
            )
            self.assertLess(level["max_difference_m"], 1e-13)
            self.assertLess(level["reflected_relative_force"], 1e-10)
            self.assertEqual(
                level["full_nodes"], 2 * level["front_nodes"] - level["common_nodes"]
            )
            if i == 1:
                check(level, study(i))
