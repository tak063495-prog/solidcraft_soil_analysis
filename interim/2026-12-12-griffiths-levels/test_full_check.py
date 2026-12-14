"""Exercise the independent five-plane check with only the retained fields."""

import gzip
import tempfile
import unittest
from pathlib import Path

import numpy as np
from audit_level import HERE
from capture_depth import FULL_MESH
from fine_check import depth_metrics, positions, spread
from fine_half import geometry
from fine_history import PAGE, embedded
from full_check import load_field, measures, same_load
from secant_path import read


class FullWidthTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mesh = geometry()[1]
        cls.history = embedded(PAGE)
        cls.path = HERE / "fine-full-1.json"
        cls.report = read(cls.path)
        cls.u = load_field(cls.path, cls.report)
        _, cls.grid, cls.sites, cls.xz = positions(cls.mesh)

    def test_elastic_checkpoint_uses_the_actual_back_plane(self):
        d = self.report
        self.assertEqual(d["mesh_sha256"], FULL_MESH)
        self.assertNotEqual(d["job_id"], self.history["job_id"])
        self.assertTrue(d["independent_full_width_solve"])
        self.assertIsNone(d["verification"])
        self.assertIsNone(d["benchmark_verdict"])
        self.assertIsNone(d["full_displacement_metrics"])
        state = d["full"]
        self.assertEqual(state["source"]["job_id"], d["job_id"])
        self.assertEqual(state["progress"], 0.25)
        self.assertEqual(state["accepted"], [i / 32 for i in range(1, 9)])
        self.assertAlmostEqual(state["measured"]["vertical_kn"], -1100)
        self.assertLess(state["measured"]["relative_force"], 1e-8)
        self.assertLess(state["measured"]["max_normalized_yield"], 0)
        self.assertEqual(d["materials"]["full"]["positive"], 0)
        m = measures(self.mesh, state, self.history, self.u, False)
        self.assertEqual(m, {k: d[k] for k in m})
        self.assertEqual(m["reference_three"]["reference_node"], 659)
        self.assertIsNone(m["all_five"]["reference_node"])
        self.assertGreater(m["all_five"]["gap_mm"], m["reference_three"]["gap_mm"])
        self.assertGreater(m["mirror_difference"]["mm"], 0)
        self.assertLess(m["mirror_difference"]["mm"], 1e-10)
        self.assertTrue(m["at_same_load"]["same_steps"])
        self.assertLess(m["at_same_load"]["maximum"]["mm"], 1e-9)
        with self.assertRaisesRegex(ValueError, "reflected field"):
            spread(self.mesh, self.u)

    def test_half_gravity_has_plastic_points_on_both_sides(self):
        path = HERE / "fine-full-2.json"
        d = read(path)
        u = load_field(path, d)
        state = d["full"]
        self.assertEqual(d["job_id"], self.report["job_id"])
        self.assertEqual(state["accepted"][:8], self.report["full"]["accepted"])
        self.assertEqual(state["accepted"][-1], 0.5)
        self.assertEqual(state["rejected"], [])
        self.assertAlmostEqual(state["measured"]["vertical_kn"], -2200)
        self.assertLess(state["measured"]["relative_force"], 1e-8)
        mat = d["materials"]
        self.assertEqual(mat["full"]["positive"], 77244)
        self.assertAlmostEqual(mat["full"]["volume_fraction"], 0.3702380332)
        self.assertAlmostEqual(
            mat["full"]["work_kn_m"],
            mat["front"]["work_kn_m"] + mat["back"]["work_kn_m"],
        )
        self.assertGreater(mat["front"]["positive"], 0)
        self.assertGreater(mat["back"]["positive"], 0)
        metrics = measures(self.mesh, state, self.history, u, False)
        self.assertEqual(metrics, {k: d[k] for k in metrics})
        self.assertIsNone(d["full_displacement_metrics"])
        self.assertTrue(d["at_same_load"]["same_steps"])
        self.assertLess(d["at_same_load"]["maximum"]["mm"], 1e-10)
        self.assertEqual(d["reference_three"]["reference_node"], 138)

    def test_half_comparison_does_not_interpolate_progress(self):
        values = self.u[self.grid][:, :, [0, 2]]
        state = dict(self.report["full"], progress=0.2500001)
        self.assertIsNone(same_load(state, self.history, values, self.xz, self.sites))
        state.update(progress=0.25, rejected=[[0, 0.1]])
        delta = same_load(state, self.history, values, self.xz, self.sites)
        self.assertFalse(delta["same_steps"])
        with self.assertRaisesRegex(ValueError, "premature scoring"):
            measures(self.mesh, state, self.history, self.u, True)

    def test_full_width_has_no_mirror_constraint(self):
        u = np.zeros_like(self.u)
        u[self.grid[4, self.sites[8]], 0] = 0.002
        u[self.grid[1, self.sites[4]], 2] = 0.003
        m = depth_metrics(self.mesh, u, False, reflected=False)
        self.assertEqual(m["reference_three"]["gap_mm"], 2)
        self.assertEqual(m["reference_three"]["reference_node"], 9)
        self.assertEqual(m["reference_five"]["gap_mm"], 3)
        self.assertEqual(m["reference_five"]["reference_node"], 5)
        u[1, 1] = 1e-12
        with self.assertRaisesRegex(ValueError, "plane strain"):
            depth_metrics(self.mesh, u, False, reflected=False)

    def test_changed_or_shortened_field_rejected(self):
        raw = gzip.decompress(self.path.with_suffix(".bin.gz").read_bytes())
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "bad.json"
            for altered in (raw[:-8], bytes([raw[0] ^ 1]) + raw[1:]):
                p.with_suffix(".bin.gz").write_bytes(gzip.compress(altered))
                with self.assertRaisesRegex(ValueError, "different displacement"):
                    load_field(p, self.report)
