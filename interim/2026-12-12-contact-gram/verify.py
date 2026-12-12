"""Independent numerical checks for the interpolation and norm estimates."""

from pathlib import Path
import json
import math
import unittest

import numpy as np

from contact_gram import chain, spectral_upper
from nominal import mass, project_coeff

HERE = Path(__file__).resolve().parent


class Controls(unittest.TestCase):
    def test_mass_by_gauss_duffy(self):
        # An unrelated product Gauss rule integrates all shape products.
        x, w = np.polynomial.legendre.leggauss(6)
        x, w = (1 + x) / 2, w / 2
        uv = [(u, (1 - u) * v, (1 - u) * (1 - v)) for u in x for v in x]
        weights = np.array(
            [2 * (1 - u) * a * b for u, a in zip(x, w, strict=True) for b in w]
        )

        def basis(alpha):
            return (
                24
                / math.prod(math.factorial(i) for i in alpha)
                * np.prod(np.asarray(uv) ** alpha, axis=1)
            )

        b = np.column_stack([basis(a) for a in chain.face.base.prev.ALPHA])
        np.testing.assert_allclose(
            mass(), b.T @ (weights[:, None] * b), rtol=3e-14, atol=1e-16
        )

    def test_disk_projection(self):
        rng = np.random.default_rng(213)
        # Compare all three branches and a nearly flat slip field. The random
        # combinations need not even be restricted to triangular coordinates.
        for shift, width, radius in [
            (0, 1, 10),
            (0, 1, 1),
            (2, 0.2, 1),
            (10, 0.0001, 0.3),
        ]:
            t = rng.uniform(-width, width, (200, 15, 2)) + [shift, 0]
            r = rng.uniform(0.8, 1.2, (200, 15)) * radius
            value, bound, mixed = project_coeff(t, r)
            weights = rng.dirichlet(np.ones(15), size=40)
            v = weights @ t
            rr = r @ weights.T
            projected = (
                v
                * np.minimum(1, rr / np.maximum(np.linalg.norm(v, axis=2), 1e-40))[
                    :, :, None
                ]
            )
            error = np.linalg.norm((projected - v) - weights @ value, axis=2).max(1)
            self.assertTrue((error <= bound + 1e-13).all())
            if shift == 0 and radius == 1:
                self.assertTrue(mixed.any())

    def test_spectral_bound(self):
        rng = np.random.default_rng(833)
        for n in (1, 8, 32):
            for rank in (1, n):
                a = rng.normal(size=(rank, n))
                matrix = a.T @ a
                self.assertGreaterEqual(
                    spectral_upper(matrix), np.linalg.eigvalsh(matrix)[-1]
                )
        self.assertEqual(spectral_upper(np.zeros((2, 2))), 0)

    def test_saved_paths(self):
        for sign in ("minus", "plus"):
            source = json.loads((HERE / (sign + ".json")).read_text(encoding="utf-8"))
            self.assertEqual(source["sign"], sign)
            self.assertIsNone(source["full_history_relative_upper"])
            self.assertEqual((source["total"], source["threshold"]), (4156, 0.001))
            previous = 828 if sign == "minus" else 829
            history = 0.0
            for row in source["steps"]:
                self.assertEqual(row["step"], previous + 1)
                self.assertEqual(row["unresolved"], 0)
                self.assertAlmostEqual(row["history_nm"], history * 1e9, places=11)
                shift = row["shift_nm"]
                q = row["contraction"]
                eta = (
                    row["action_nm"] + row["nominal_error_nm"] + row["history_nm"]
                ) * (1 + 1e-9) + row["guard_nm"]
                image = shift + eta + (10 - shift) * q
                self.assertAlmostEqual(row["image_nm"], image, places=11)
                self.assertEqual(row["included"], q < 1 and image < 10)
                if not row["included"]:
                    self.assertIsNone(row["radius_m"])
                    self.assertEqual(row, source["steps"][-1])
                    break
                self.assertAlmostEqual(
                    row["radius_m"] * 1e9, eta / (1 - q) * (1 + 1e-12), places=11
                )
                self.assertAlmostEqual(
                    row["original_center_radius_m"] * 1e9,
                    shift + row["radius_m"] * 1e9,
                    places=11,
                )
                self.assertLess(row["original_center_radius_m"], 1e-8)
                previous = row["step"]
                history += row["history_increment_m"]
            self.assertEqual(source["consecutive"], previous)
            self.assertGreaterEqual(previous, 834)


if __name__ == "__main__":
    unittest.main()
