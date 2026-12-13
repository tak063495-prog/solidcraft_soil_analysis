import unittest

import numpy as np
from force_transfer import FORCE_TOL, RESULT, STRESS_TOL, anchor, reaction_map, read


class ForceTransfer(unittest.TestCase):
    def test_single_spring_and_residual(self):
        # One free displacement, one prescribed. A bulk spring to ground plus
        # the interface with jump (u_prescribed - u_free).
        c = np.zeros((1, 3, 2))
        c[0, 1] = [-1, 1]
        a, b = reaction_map(
            np.diag([2.0, 0.0]),
            c,
            np.array([80.0]),
            np.array([6.0]),
            np.array([0.5]),
            np.array([True]),
            [1],
            [0],
        )
        np.testing.assert_allclose(a, [[0, -6 / 5]])
        np.testing.assert_allclose(b, [-3 / 5])

    def test_direct_equilibrium_reconstruction(self):
        rng = np.random.default_rng(1129)
        t = rng.standard_normal((13, 13))
        k = t.T @ t + np.eye(13)
        top = [0, 2]
        free = np.arange(4, 13)
        c = rng.standard_normal((7, 3, 13))
        w, kn, kt = rng.uniform(0.2, 1, size=(3, 7))
        for mask in (
            np.zeros(7, dtype=bool),
            np.arange(7) % 2 == 0,
            np.ones(7, dtype=bool),
        ):
            a, b = reaction_map(k, c, kn, kt, w, mask, top, free)
            response = []
            for _ in range(2):
                slip = rng.normal(size=(7, 2))
                residual = rng.normal(size=9)
                H = k.copy()
                g = np.zeros(13)
                for i in np.flatnonzero(mask):
                    local = w[i] * np.diag([kt[i], kt[i], kn[i]])
                    H += c[i].T @ local @ c[i]
                    g += c[i].T @ local @ np.r_[slip[i], 0]
                u = np.zeros(13)
                u[free] = np.linalg.solve(H[np.ix_(free, free)], g[free] + residual)
                reaction = (H @ u - g)[top].sum()
                response.append((reaction, slip, residual))
            (x, s, f), (y, z, q) = response
            self.assertAlmostEqual(x - y, (a * (s - z)).sum() + b @ (f - q), places=12)
            self.assertFalse(a[~mask].any())

    def test_anchor_skips_old_plastic_slip(self):
        closed = np.array([[0, 0], [1, 0], [1, 1]], dtype=bool)
        slip = np.full((3, 4, 2, 3), 0.125)
        slip[:, 2:, 0, 0] += 0.02
        slip[:, 3:, 0, 0] += 0.04
        slip[:, 3:, 1, 0] -= 0.01
        jump = np.zeros((3, 3, 2, 3))
        jump[:, :, :, 0] = [0.24, 0.11]
        traction = np.zeros_like(jump)
        traction[:, 1, 0, 0] = 0.2
        traction[:, 2, 0, 0] = -0.2
        traction[:, 2, 1, 0] = 0.2
        kt = np.full(2, 10.0)
        kn = np.full(2, 50.0)
        ref, inc, err = anchor(jump, traction, slip, closed, kt, kn)
        np.testing.assert_allclose(ref[0], [[0.2, 0], [0.1, 0]], atol=1e-14)
        np.testing.assert_allclose(inc[0, 2, :, 0], [0.06, -0.01])
        self.assertLess(err, 1e-14)
        traction[0, 2, 0, 0] += 1e-7
        with self.assertRaisesRegex(ValueError, "reclosure reference"):
            anchor(jump, traction, slip, closed, kt, kn)
        with self.assertRaisesRegex(ValueError, "nonmonotone"):
            anchor(jump, traction, slip, closed[::-1], kt, kn)

    def test_saved(self):
        data = read(RESULT)
        self.assertEqual(data["stress_limit_kpa"], STRESS_TOL)
        self.assertEqual(data["force_limit_kn"], FORCE_TOL)
        original = data["routes"]["original"]
        self.assertEqual(original, data["routes"]["alternate"])
        for route, r in data["routes"].items():
            self.assertLess(r["max_force_kn"], 2e-12)
            self.assertLess(r["max_stress_kpa"], 5e-12)
            margin = r["combined"]["margin_kn2"]
            self.assertGreater(margin, 0)
            for key in ("total", "anchor", "slip"):
                self.assertAlmostEqual(
                    sum(p[key]["margin_kn2"] for p in r["points"]) * 1e12,
                    r["all_points"][key]["margin_kn2"] * 1e12,
                    places=8,
                )
            self.assertEqual(
                r["all_points"]["slip"]["margin_kn2"] < 0,
                route in ("original", "alternate"),
            )
        self.assertAlmostEqual(
            original["all_points"]["slip"]["margin_kn2"] * 1e12, -1.406551, places=5
        )
        self.assertTrue(
            all(
                x["slip"]["margin_kn2"] < 0
                for x in original["by_first_closed"].values()
            )
        )


if __name__ == "__main__":
    unittest.main()
