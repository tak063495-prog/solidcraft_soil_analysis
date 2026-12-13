import json
import unittest

import numpy as np
from assembly_inputs import EXCLUDE, TRIALS, merge
from batch import HERE
from physical_assembly import (
    BITS,
    FIELD_BITS,
    SCALE,
    assemble,
    contributions,
    elements,
    lift,
    log_ratio,
)


def contract(geom, exponents, values):
    field = lift(values, FIELD_BITS)[0]
    return assemble(len(geom["free"]), elements(geom), exponents, field)


class PhysicalAssembly(unittest.TestCase):
    def test_compressed_order_shear_asymmetry_and_sign(self):
        # Two free DOFs in reversed order. A constrained component must disappear.
        b = np.zeros((1, 1, 6, 3))
        b[0, 0, (0, 2, 5), (0, 1, 2)] = (0.5, -4, 2)
        geom = {
            "free": np.array([7, 1]),
            "dofs": np.array([[1, 3, 7]]),
            "weights": np.array([[0.25]]),
            "b": b,
        }
        values = np.zeros((1, 42))
        values[0, [0, 2, 5]] = [2, 100, -3]
        values[0, 6 + 5] = -2
        values[0, 6 + 6 * 5] = 7
        f, k, f2, k2 = contract(geom, [2], values)
        np.testing.assert_array_equal(f, [6 * SCALE, -SCALE])
        np.testing.assert_array_equal(k, [[0, -2 * SCALE], [7 * SCALE, 0]])
        self.assertEqual(f2, [37 * SCALE**2])
        self.assertEqual(k2, [53 * SCALE**2])

    def test_cancellation_preserves_a_sub_binary64_point(self):
        geom = {
            "free": np.array([2]),
            "dofs": np.full((3, 1), 2),
            "weights": np.ones((3, 1)),
            "b": np.zeros((3, 1, 6, 1)),
        }
        geom["b"][:, 0, 0, 0] = 1
        values = np.zeros((3, 42))
        values[:, [0, 6]] = np.array([[1], [1], [-1]])
        exponents = [0, -3616, 0]
        f, k, f2, k2 = contract(geom, exponents, values)
        tiny = 1 << (BITS - 3616)
        self.assertEqual(f[0], -tiny)
        self.assertEqual(k[0, 0], tiny)
        self.assertEqual(f2, [SCALE**2, tiny**2, SCALE**2])
        self.assertEqual(k2, f2)
        info = contributions(f2, tiny**2, exponents)
        self.assertEqual(info["small_point_log10_ratios"], {"1": 0.0})
        self.assertIsNone(log_ratio(0, 1))
        with self.assertRaisesRegex(ValueError, "physical scale"):
            contract(geom, [0, -BITS, 0], values)
        with self.assertRaisesRegex(ValueError, "coverage"):
            contract(geom, exponents + [1], np.zeros((4, 42)))

    def test_precision_is_checked_before_assembly(self):
        with self.assertRaisesRegex(ValueError, "binary input"):
            lift(np.array([0.5]), 0)

    def test_scatter_against_full_float_equations(self):
        rng = np.random.default_rng(1213)
        b = rng.normal(size=(3, 7, 6, 9))
        w = rng.random((3, 7))
        dofs = np.arange(15)[np.arange(0, 9, 3)[:, None] + np.arange(9)]
        free = np.array([12, 3, 8, 6, 7])
        values = rng.normal(size=(21, 42))
        powers = rng.integers(-8, 5, size=21)
        f, k, _, _ = contract(
            {"b": b, "weights": w, "dofs": dofs, "free": free}, powers, values
        )
        physical = np.ldexp(values, powers[:, None])
        stress = physical[:, :6].reshape(3, 7, 6)
        c = physical[:, 6:].reshape(3, 7, 6, 6).swapaxes(-1, -2)
        force = np.zeros(15)
        tangent = np.zeros((15, 15))
        np.add.at(force, dofs, -np.einsum("eqai,eqa,eq->ei", b, stress, w))
        ke = np.einsum("eqai,eqab,eqbj,eq->eij", b, c, b, w)
        for ids, block in zip(dofs, ke, strict=True):
            tangent[np.ix_(ids, ids)] += block
        np.testing.assert_allclose(
            (f / SCALE).astype(float), force[free], atol=1e-12, rtol=1e-14
        )
        np.testing.assert_allclose(
            (k / SCALE).astype(float),
            tangent[np.ix_(free, free)],
            atol=1e-12,
            rtol=1e-14,
        )

    def test_all_points_rejoin_in_parent_order(self):
        grid = np.arange(len(TRIALS) * 1296).reshape(-1, 1296)
        mask = np.isin(np.arange(1296), EXCLUDE)
        np.testing.assert_array_equal(
            merge(grid[:, mask].ravel(), grid[:, ~mask].ravel()), grid
        )

    def test_saved_physical_comparison(self):
        data = json.loads((HERE / "assembly.json").read_bytes())
        self.assertEqual(data["free_dofs"], 348)
        self.assertEqual(data["points_per_trial"], 1296)
        self.assertEqual(list(data["trials"]), list(map(str, TRIALS)))
        small = {"29", "272", "351", "352", "378", "381"}
        for trial in data["trials"].values():
            original = trial["modes"]["1"]
            self.assertLess(
                abs(
                    original["relative_force"]
                    - trial["recorded_original_relative_force"]
                ),
                2e-15,
            )
            self.assertTrue(9e-4 < original["force_diff_over_residual"] < 1e-3)
            self.assertTrue(2.9e-6 < original["tangent_diff_over_tangent"] < 3.1e-6)
            self.assertEqual(set(trial["modes"]), {"1", "selected", "16", "128"})
            for row in trial["modes"].values():
                for name, point in (("force", 297), ("tangent", 251)):
                    info = row[name]
                    self.assertEqual(info["largest_points"][0]["point"], point)
                    self.assertEqual(set(info["small_point_log10_ratios"]), small)
                    self.assertLess(info["small_sum_log10_upper"], -468)


if __name__ == "__main__":
    unittest.main()
