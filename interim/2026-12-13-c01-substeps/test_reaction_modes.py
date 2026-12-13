import copy
import math
import unittest

import numpy as np
from reaction_modes import (
    GRID,
    HASHES,
    MESH,
    RESULT,
    components,
    metric,
    read,
    sha,
    split_face,
)


class ReactionModes(unittest.TestCase):
    def setUp(self):
        self.xyz = np.array([[i, j, 0.0] for i in (-1, 0, 1) for j in (-1, 0, 1)])

    def test_known_modes(self):
        # Opposite radial vectors have zero force and zero torque.
        remaining = self.xyz * [1.0, -1.0, 0.0]
        couple = np.cross([0.3, -0.4, 0.7], self.xyz)
        mean = np.broadcast_to([1.0, -2.0, 3.0], self.xyz.shape)
        force = remaining + mean + couple
        a, b, c = split_face(force, self.xyz + [3, 4, 5])
        for computed, expected in zip(
            [a, b, c], [mean, couple, remaining], strict=True
        ):
            np.testing.assert_allclose(computed, expected, rtol=0, atol=1e-14)
        with self.assertRaisesRegex(ValueError, "degenerate"):
            split_face(force, self.xyz * [1, 0, 0])

    def test_rotation_and_reordering(self):
        rng = np.random.default_rng(17)
        q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        f = rng.standard_normal((2, 7, 9, 3))
        order = rng.permutation(9)
        a = split_face(f, self.xyz)
        b = split_face(f[:, :, order] @ q, self.xyz[order] @ q)
        for x, y in zip(a, b, strict=True):
            np.testing.assert_allclose(x[:, :, order] @ q, y, rtol=0, atol=1e-14)

    def test_interior_and_face_groups(self):
        mesh = read(MESH)
        p = np.random.default_rng(11).normal(size=(2, GRID, 54, 3))
        blocks = components(p, mesh)
        self.assertEqual(len(blocks), 7)
        self.assertEqual(blocks["other"].shape, (2, GRID, 36, 3))
        for metric_name in ("coarse_norm", "fine_norm"):
            self.assertAlmostEqual(
                sum(metric(v)[metric_name] ** 2 for v in blocks.values())
                / metric(p)[metric_name] ** 2,
                1,
            )
        bad = copy.deepcopy(mesh)
        bad["node_sets"]["top"][0] = mesh["node_sets"]["bottom"][1]
        with self.assertRaisesRegex(ValueError, "face IDs"):
            components(p, bad)
        self.assertIsNone(metric(p * 0)["observed_order"])

    def test_saved(self):
        data = read(RESULT)
        self.assertEqual(data["reports_sha256"], HASHES)
        self.assertEqual(data["mesh_sha256"], sha(MESH))
        routes = data["routes"]
        self.assertEqual(routes["original"], routes["alternate"])
        for name, expected in (
            ("opening-80", 0.2061),
            ("opening-90", 0.12035),
            ("original", 0.04154),
        ):
            r = routes[name]
            top = r["top_resultant"]
            self.assertAlmostEqual(top["observed_order"], expected, places=4)
            self.assertGreater(top["cosine"], 0.99)
            for k in ("coarse_norm", "fine_norm"):
                self.assertAlmostEqual(
                    top[k], 3 * r["components"]["top_uniform"][k], places=15
                )
                self.assertAlmostEqual(
                    sum(r["top_axis"][v][k] ** 2 for v in "xyz") / top[k] ** 2, 1
                )
            for phase in ("open", "closing", "closed"):
                for k in ("coarse_kn2", "fine_kn2", "margin_kn2"):
                    total = r["all"]["phases"][phase][k]
                    parts = sum(v["phases"][phase][k] for v in r["components"].values())
                    self.assertTrue(
                        math.isclose(total, parts, rel_tol=1e-10, abs_tol=1e-26)
                    )
        self.assertLess(routes["original"]["components"]["other"]["cosine"], 0)
        self.assertGreater(routes["original"]["top_axis"]["z"]["observed_order"], 0.6)


if __name__ == "__main__":
    unittest.main()
