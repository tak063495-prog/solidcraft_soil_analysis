"""Check sample identity and exact geometry independently of nonlinear results."""

import unittest

import numpy as np
from cell_audit import ROOT, cell, loads, prolong, read


class PressureCell(unittest.TestCase):
    def test_distributed_samples(self):
        samples = ROOT / "examples"
        self.assertEqual(
            tuple(
                read(samples / name)
                for name in (
                    "nc-cell-t96-graded-mesh.json",
                    "ground-nc-cell.json",
                    "stages-nc-cell.json",
                )
            ),
            cell(1, base_height=0.1875),
        )
        for level, n in enumerate((12, 96)):
            model = cell(level)
            actual = tuple(
                read(samples / name)
                for name in (
                    f"nc-cell-t{n}-mesh.json",
                    "ground-nc-cell.json",
                    "stages-nc-cell.json",
                )
            )
            self.assertEqual(actual, model)
            mesh, ground, case = model
            self.assertEqual(
                ground["initialization"]["geostatic"]["base_loads"]["surface_loads"][0][
                    "face_set"
                ],
                "chamber",
            )
            self.assertEqual(
                {x["node_set"] for x in case["boundary"]["constraints"]}, {"bottom"}
            )
            self.assertEqual(
                {i for i, node in enumerate(mesh["nodes"]) if node[2] == 0},
                set(mesh["node_sets"]["bottom"]),
            )
            f = mesh["face_sets"]
            bottom = set(mesh["node_sets"]["bottom"])
            seam = set(mesh["node_sets"]["Seam:a"] + mesh["node_sets"]["Seam:b"])
            for face in f["chamber"]:
                self.assertFalse(set(face) <= bottom or set(face) <= seam)
            live = np.asarray(mesh["region_ids"]) == 1
            for active, p in [(live, 100.0), (np.ones(n, bool), 0.0)]:
                net, cut = loads(mesh, active, 0.0)
                np.testing.assert_allclose(cut.sum(axis=0), [0, 0, -p], atol=1e-11)
                np.testing.assert_allclose(
                    net.sum(axis=0), [0, 0, -110] if p else [1, 0.5, -120], atol=1e-11
                )

    def test_prolongation_preserves_discontinuous_quadratic_field(self):
        def sample(m):
            x, y, z = np.asarray(m["nodes"]).T
            jump = np.zeros_like(z)
            jump[m["node_sets"]["Seam:b"]] = 1
            jump[z > 0.5] = 1
            return np.stack([x * y + jump, z * z - x, z * x + y], axis=1)

        c, f = cell(0)[0], cell(1)[0]
        np.testing.assert_allclose(
            prolong(f, c, sample(c)), sample(f), rtol=0, atol=1e-14
        )

    def test_grading_preserves_every_straight_edge_and_layer_weight(self):
        for h in (0.125, 0.1875):
            m = cell(1, base_height=h)[0]
            f, _ = loads(m, np.asarray(m["region_ids"]) == 1, 0.0)
            np.testing.assert_allclose(f.sum(axis=0), [0, 0, -110], atol=1e-11)

    def test_parameter_limits(self):
        for kw in ({"divisions": 0}, {"refine_path": 0}, {"order": 1}, {"level": 3}):
            with self.assertRaises(ValueError):
                cell(**kw)
