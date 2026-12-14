"""Check prism conformity, invariants and the independent elastic control."""

import unittest
from collections import Counter
from itertools import combinations

import numpy as np
from depth_elastic import (
    EDGES,
    GEOMETRY,
    OUT,
    REFERENCE,
    audit,
    check,
    element_blocks,
    load,
    load_reference,
    planes,
    slope_mesh,
    split,
)


def faces(mesh):
    raw = Counter(
        tuple(sorted(f)) for tet in mesh["tetrahedra"] for f in combinations(tet, 3)
    )
    if set(raw.values()) != {1, 2}:
        raise ValueError("non-manifold tetrahedra")
    return [f for f, count in raw.items() if count == 1]


class DepthSplitTests(unittest.TestCase):
    def test_upper_points_preserve_the_permuted_gauss_rule(self):
        import sys

        from depth_split import ROOT, mesh_for

        sys.path.insert(0, str(ROOT / "scripts"))
        from slope_section import volume_rule

        parent = slope_mesh(load(GEOMETRY), 1)[0]
        mirror = mesh_for(parent, "mirror")
        paired = mesh_for(parent, "paired")
        self.assertEqual(mirror["nodes"], paired["nodes"])
        np.testing.assert_array_equal(
            np.sort(mirror["tetrahedra10"], axis=1),
            np.sort(paired["tetrahedra10"], axis=1),
        )
        self.assertEqual(mirror["tetrahedra10"][:1200], paired["tetrahedra10"][:1200])
        xyz = np.array(paired["nodes"])
        corners = xyz[np.asarray(paired["tetrahedra"])]
        rule = volume_rule()
        points = corners[:, :1] + rule[:, :3] @ (corners[:, 1:] - corners[:, :1])
        front = points[:1200].copy()
        front[:, :, 1] = 1 - front[:, :, 1]
        order = np.arange(27).reshape(9, 3)[:, ::-1].ravel()
        np.testing.assert_allclose(front, points[1200:, order], atol=2e-14, rtol=0)
        np.testing.assert_allclose(rule[:, 3], rule[order, 3], atol=1e-16, rtol=0)
        self.assertEqual(len(faces(mirror)), len(faces(paired)))

    def test_two_layers_retain_separate_interior_planes(self):
        from depth_split import mesh_for
        from griffiths_prism import reflect_upper

        mesh = slope_mesh(load(GEOMETRY), 1)[0]
        original = mesh_for(mesh, "straight")
        mirror = mesh_for(mesh, "mirror")
        self.assertEqual(original["nodes"], mirror["nodes"])
        self.assertEqual(original["node_sets"], mirror["node_sets"])
        self.assertEqual(original["tetrahedra10"][:1200], mirror["tetrahedra10"][:1200])
        self.assertEqual(len(faces(original)), len(faces(mirror)))
        xyz = np.array(mirror["nodes"])
        self.assertEqual(planes(mirror, np.arange(5) / 4).shape, (5, 861))
        self.assertFalse(
            any(np.all(xyz[list(face), 1] == 0.5) for face in faces(mirror))
        )
        with self.assertRaisesRegex(ValueError, "two Tet10"):
            reflect_upper(mesh)
        with self.assertRaisesRegex(ValueError, "source geometry"):
            mesh_for(original, "mirror")
        with self.assertRaisesRegex(ValueError, "unknown"):
            mesh_for(mesh, "bad")
        original["node_sets"]["fixed_x"].pop(0)
        with self.assertRaisesRegex(ValueError, "asymmetric supports"):
            reflect_upper(original)

    def test_same_nodes_support_and_conforming_faces(self):
        for n in (1, 2):
            parent, _ = slope_mesh(load(GEOMETRY), n)
            xyz = np.asarray(parent["nodes"])
            boundary = faces(parent)

            def fronts(fs, xyz=xyz):
                return {f for f in fs if np.ptp(xyz[list(f), 1]) == 0}

            original = fronts(boundary)
            self.assertEqual(len(original), 800 * n * n)
            for key in ("x", "reverse"):
                altered = split(parent, key)
                for name in parent.keys() - {"tetrahedra10", "tetrahedra"}:
                    self.assertEqual(altered[name], parent[name])
                new_faces = faces(altered)
                self.assertEqual(len(new_faces), len(boundary))
                self.assertEqual(fronts(new_faces), original)
                cells = np.array(altered["tetrahedra10"])
                vertices = xyz[cells[:, :4]]
                self.assertTrue(
                    np.all(np.linalg.det(vertices[:, 1:] - vertices[:, :1]) > 0)
                )
                for k, (i, j) in enumerate(EDGES):
                    np.testing.assert_allclose(
                        xyz[cells[:, k + 4]],
                        (vertices[:, i] + vertices[:, j]) / 2,
                        rtol=0,
                        atol=1e-12,
                    )
                np.testing.assert_array_equal(planes(parent), planes(altered))

    def test_unsupported_layouts_are_rejected(self):
        mesh, _ = slope_mesh(load(GEOMETRY), 1)
        with self.assertRaisesRegex(ValueError, "unknown prism"):
            split(mesh, "other")
        with self.assertRaisesRegex(ValueError, "single|one prismatic"):
            split(slope_mesh(load(GEOMETRY), 1, 2)[0])
        mesh["tetrahedra10"][0][5] += 1
        with self.assertRaisesRegex(ValueError, "parent split"):
            split(mesh)

    def test_exact_energy_and_resultant_for_an_affine_field(self):
        vertices = np.array(
            [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.5, 1.0, 0.0], [0.25, 0.25, 3.0]]
        )
        nodes = np.vstack(
            (vertices, [(vertices[i] + vertices[j]) / 2 for i, j in EDGES])
        )
        stiffness, forces = element_blocks(vertices[None], 100000, 0.3, 20.0)
        k, f = stiffness[0], forces[0]
        np.testing.assert_allclose(k, k.T, rtol=1e-12, atol=1e-10)
        np.testing.assert_allclose(f.reshape(-1, 2).sum(axis=0), [0.0, -20.0])
        np.testing.assert_allclose(
            f.reshape(-1, 2).T @ nodes, np.outer([0.0, -20.0], vertices.mean(axis=0))
        )
        x, y, z = nodes.T
        for motion in (np.ones(20), np.column_stack([z, -x]).ravel()):
            np.testing.assert_allclose(k @ motion, 0, rtol=0, atol=1e-9)
        # The displacements depend on depth even with the y component constrained.
        u = np.column_stack((2 * x + 3 * y + 4 * z, -x + 5 * y + 6 * z)).ravel()
        mu = 100000 / 2.6
        lam = mu * 1.5
        expected = (
            lam * (2 + 6) ** 2
            + 2 * mu * (2**2 + 6**2)
            + mu * (3**2 + 5**2 + (4 - 1) ** 2)
        )
        self.assertAlmostEqual((u @ k @ u) / expected, 1.0, places=12)

    def test_pinned_elastic_probe_and_reversal(self):
        data = load(OUT)
        self.assertEqual(data["model"], "elastic_only")
        self.assertIsNone(data["plastic_verdict"])
        check(data["levels"]["1"], audit(1, load_reference(REFERENCE)))
        for rows in data["levels"].values():
            self.assertLess(rows["reverse"]["max_reflection_error_m"], 1e-11)
            self.assertEqual(
                rows["reverse"]["node_102_counts"],
                rows["original"]["node_102_counts"][::-1],
            )
            for row in rows.values():
                self.assertGreater(row["work_kn_m"], 0)
                self.assertLess(row["force_residual_ratio"], 1e-9)
        rows = data["levels"]["2"]
        self.assertLess(
            rows["x"]["node_102_gap_mm"], rows["original"]["node_102_gap_mm"]
        )
        self.assertGreater(
            rows["x"]["max_reference_gap_mm"], rows["original"]["max_reference_gap_mm"]
        )
