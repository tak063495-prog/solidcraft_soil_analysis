import unittest
from pathlib import Path

import numpy as np
from audit import inputs, read, support_function


class ExcavationTests(unittest.TestCase):
    def test_bottom_pressure_supported_by_the_new_midside_nodes(self):
        import fem_reference as ref

        mesh, ground, _ = inputs("original")
        surface = ground["initialization"]["geostatic"]["base_loads"]["surface_loads"][
            0
        ]
        self.assertEqual(
            surface, {"kind": "pressure", "face_set": "exterior", "pressure_kpa": 100.0}
        )
        xyz = np.array(mesh["nodes"])
        fixed = mesh["node_sets"]["bottom"]
        omitted = np.setdiff1d(np.flatnonzero(xyz[:, 2] == 0), fixed)
        topology = ref.topology(mesh)
        force = np.zeros_like(xyz)
        for face in mesh["face_sets"]["exterior"]:
            if np.all(xyz[face, 2] == 0):
                qp = ref.face(mesh, topology[tuple(sorted(face))][0], face)
                force[qp["nodes"]] += qp["shape"].T @ (
                    -surface["pressure_kpa"] * qp["area_vector"]
                )
        np.testing.assert_allclose(
            force[omitted].sum(axis=0), [0, 0, 100], atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(force[fixed], 0, atol=1e-11, rtol=0)

    def test_continuous_trace_is_distinct_from_legacy_ids(self):
        mesh, ground, case = inputs("original")
        base, g, c = inputs("bottom")
        self.assertEqual(ground, g)
        self.assertEqual(case, c)
        removed = mesh["node_sets"].pop("bottom")
        fixed = base["node_sets"].pop("bottom")
        self.assertEqual(mesh, base)
        self.assertEqual(len(removed), 9)
        self.assertTrue(set(removed) < set(fixed))
        self.assertEqual(
            set(fixed), {i for i, p in enumerate(base["nodes"]) if p[2] == 0}
        )
        self.assertEqual(len(fixed), 25)

    def test_side_constraints_do_not_cross_joint(self):
        for name in ["side9", "supported"]:
            mesh, _, case = inputs(name)
            upper = set(mesh["node_sets"]["Seam:b"])
            self.assertEqual(len(case["boundary"]["constraints"]), 5)
            for k, key in enumerate(["lower_x", "lower_y"]):
                ids = set(mesh["node_sets"][key])
                self.assertTrue(ids.isdisjoint(upper))
                self.assertTrue(ids.isdisjoint(mesh["node_sets"]["bottom"]))
                self.assertTrue(
                    all(
                        mesh["nodes"][i][2] <= 0.5 and mesh["nodes"][i][k] in (0, 1)
                        for i in ids
                    )
                )
                self.assertEqual(
                    case["boundary"]["constraints"][k + 3]["direction"],
                    np.eye(3)[k].tolist(),
                )

    def test_time_control_does_not_alter_physics(self):
        for key in ("original", "supported"):
            m, g, c = inputs(key)
            c["stages"][2]["initial_increment"] /= 2
            self.assertEqual((m, g, c), inputs(key, half=True))
            self.assertEqual(c["settings"]["relative_force_tolerance"], 1e-8)
            self.assertEqual(c["settings"]["relative_linear_tolerance"], 1e-10)
        with self.assertRaises(ValueError):
            inputs("invalid")

    def test_ellipse_extrema_use_engineering_shear(self):
        d = np.array([[1, 1, 1, 0, 0, 0], [-1, -1, -1, 0, 0, 0], [0, 0, 0, 1, 0, 0]])
        np.testing.assert_allclose(
            support_function(d, 100.0, 1.4), [300.0, 0.0, 70 / np.sqrt(3)]
        )

    def test_report_separates_turns_from_accepted_endpoints(self):
        record = read(Path(__file__).with_name("record.json"))
        jobs, arcs = record["jobs"], record["arcs"]
        for k, t in [
            ("orig-split", "peak10"),
            ("orig-split", "peak20"),
            ("half", "half20"),
            ("base-split", "support10"),
        ]:
            self.assertLess(jobs[k]["progress"], arcs[t]["peak"])
            self.assertLess(arcs[t]["peak"], jobs[k]["last_target"])
            self.assertTrue(arcs[t]["det_change"])
            self.assertLess(arcs[t]["peak_reassembled"], 1e-8)
        self.assertEqual(
            {k for k, j in jobs.items() if j["complete"]}, {"side", "repeat-side"}
        )
        for j in jobs.values():
            self.assertEqual(j["progress"] == 1, j["release_norm_kn"] == 0)
            self.assertLessEqual(j["reassembled"], 1e-8)
            self.assertLessEqual(j["max_linear"], 1e-10)
        self.assertGreater(jobs["orig-split"]["split_solves"], 0)
        self.assertLess(abs(arcs["peak10"]["peak"] - arcs["peak20"]["peak"]), 1e-10)
        self.assertGreater(record["mechanism"]["required_weighted_factor"], 1.0)
