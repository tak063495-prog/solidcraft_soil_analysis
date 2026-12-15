import unittest

import numpy as np
from branch_trace import advance, inputs
from evidence import prolongation
from limits import numerical


class ContinuationTests(unittest.TestCase):
    def test_sample_peak_and_descending_branch(self):
        # Scalar load function f(u)=u-u². The load tangent vanishes at u=1/2.
        def assemble(proc, du):
            u = du[0]
            return np.array([u - u * u]), np.array([[1 - 2 * u]]), 1, abs(u) * 0.01

        for x in (0.4, 0.5, 0.7):
            du, r = advance(
                None,
                assemble,
                np.array([1.0, 0.0]),
                x,
                0.0,
                np.array([-1.0]),
                np.array([0]),
                lambda a: np.array([a]),
            )
            self.assertAlmostEqual(r["progress"], x - x * x)
            self.assertEqual(r["sign"], np.sign(1 - 2 * x))
            self.assertAlmostEqual(du[0], x)
            self.assertLessEqual(r["force"], 1e-11)
        self.assertIsNone(
            advance(
                None,
                assemble,
                np.array([0.0, 1.0]),
                0.1,
                0.95,
                np.array([-1.0]),
                np.array([0]),
                lambda a: np.array([a]),
            )
        )

    def test_failed_material_trial_is_not_a_solution(self):
        self.assertIsNone(
            advance(
                None,
                lambda *_: None,
                np.array([1.0, 0.0]),
                0.1,
                0.5,
                np.array([-1.0]),
                np.array([0]),
                lambda a: np.array([a]),
            )
        )

    def test_preserves_quadratic_field_on_lower_half_only(self):
        def f(grid):
            x, y, z = np.array(grid["nodes"]).T
            return np.column_stack([x * y + z**2, 2 * y * z - z, x**2 - x * z])

        fine = inputs("supported")[0]
        coarse = inputs("supported-coarse")[0]
        field = f(coarse)
        top = np.unique(
            np.array(coarse["tetrahedra10"])[np.array(coarse["region_ids"]) != 1]
        )
        field[top] = 1000.0
        actual = prolongation(fine, coarse, field)
        live = np.unique(
            np.array(fine["tetrahedra10"])[np.array(fine["region_ids"]) == 1]
        )
        self.assertEqual(len(live), 125)
        self.assertEqual(np.count_nonzero(np.isfinite(actual)), 375)
        np.testing.assert_array_equal(actual[live], f(fine)[live])

    def test_comparison_preserves_residuals_and_history(self):
        a = [
            {"linear_solves": [{"elapsed_seconds": 1, "true_relative_residual": 1e-12}]}
        ]
        b = [
            {"linear_solves": [{"elapsed_seconds": 2, "true_relative_residual": 1e-12}]}
        ]
        self.assertEqual(numerical(a), numerical(b))
        b[0]["linear_solves"][0]["true_relative_residual"] = 2e-12
        self.assertNotEqual(numerical(a), numerical(b))
