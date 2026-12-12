import json
import unittest

import numpy as np
from velocity_sources import BASE, HERE, measure, replay, split


class VelocityTest(unittest.TestCase):
    def test_eight_part_reconstruction(self):
        saved = json.loads((HERE / "velocity-sources.json").read_bytes())
        results = measure()
        p23 = json.loads((BASE / "velocity.json").read_bytes())
        self.assertEqual(saved["source_sha256"], results["source_sha256"])
        for a, b, prior in zip(saved["cases"], results["cases"], p23, strict=True):
            self.assertEqual((a["point"], a["route"]), (b["point"], b["route"]))
            self.assertLess(b["condition_2"], 26)
            self.assertGreater(b["min_sliding_margin_kpa"], 0.059)
            self.assertLess(b["traction_error_kpa"], 1e-12)
            self.assertLess(b["coupled_reconstruction_error_m"], 1e-13)
            np.testing.assert_allclose(
                b["direct"]["net_m"],
                prior["traction_source_projection_on_change_m"],
                atol=2e-14,
                rtol=0,
            )
            self.assertEqual(b["direct"]["largest_positive_point"], 26)
            self.assertEqual(b["coupled"]["largest_positive_point"], b["point"])
            self.assertGreater(
                b["coupled"]["sum_m"]["direction_projector"]
                / b["velocity_change_norm_m"],
                0.94,
            )
            for name in ("direct", "coupled"):
                for key, x in b[name]["projection_m"].items():
                    np.testing.assert_allclose(
                        x, a[name]["projection_m"][key], atol=1e-13, rtol=0
                    )
                self.assertAlmostEqual(
                    sum(b[name]["net_m"]) + b[name + "_equilibrium_residual_m"],
                    b["velocity_change_norm_m"],
                    places=12,
                )

    def test_half_and_substep_attributions(self):
        coarse = json.loads((HERE / "alternate.json").read_bytes())
        fine = json.loads((HERE / "velocity-sources.json").read_bytes())["cases"]
        for a, b in zip(coarse, fine, strict=True):
            self.assertEqual((a["point"], a["route"]), (b["point"], b["route"]))
            for item, v in zip(
                a["contributions_nm"], b["direct"]["net_m"], strict=True
            ):
                self.assertLess(abs(item["total"] - v * 1e9), 5e-7)
            first = a["contributions_nm"][26]
            second = b["direct"]["projection_m"]
            self.assertGreater(first["capacity"], second["capacity"][26] * 1e9)
            self.assertLess(first["rotation"], second["rotation"][26] * 1e9)

    def test_refuse_different_partitions(self):
        import gzip

        from velocity_sources import operators

        op, _ = operators()
        with gzip.open(BASE / "outer-equilibria.json.gz", "rt") as f:
            states = json.load(f)[:3]
        j = np.einsum(
            "qij,tj->tqi",
            op.system.c,
            np.array([s["u"] for s in states]).reshape(3, -1),
        )
        q = np.array([s["traction"] for s in states])
        t = np.array([s["progress"] for s in states])
        for parts in [4, 16]:
            with self.subTest(parts=parts), self.assertRaises(AssertionError):
                split(j, q, t, parts)

    def test_affine_single_direction(self):
        t = np.array([0.0, 0.25, 1.0])
        jump = np.zeros((3, 1, 3))
        jump[:, 0, 0] = t * 1e-5
        jump[:, 0, 2] = -1e-6
        q = np.broadcast_to(np.array([0.3, 0, -1]), jump.shape)
        direct, sources, _, dv, dq, _, _ = split(jump, q, t)
        for x in (dv, dq, *direct.values(), *sources.values()):
            np.testing.assert_allclose(x, 0.0, atol=1e-14)

    def test_refuse_open_stick_and_antipodes(self):
        a = np.array([[0.0, 0.0, -1.0e-6]])
        tau = np.array([[0.3, 0.0]])
        for b in ([1.0, 0.0, 1.0], [0.0, 0.0, -2.0], [-9.0, 0.0, -1.0]):
            with self.subTest(b=b), self.assertRaises(ValueError):
                replay(a, np.array([b]) * 1.0e-6, tau, 1)


if __name__ == "__main__":
    unittest.main()
