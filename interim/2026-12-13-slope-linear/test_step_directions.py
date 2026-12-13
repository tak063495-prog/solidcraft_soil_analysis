import unittest

import numpy as np
from partition_audit import POINTS, initial_screen
from scipy.sparse import csr_matrix
from soft_direction import iterate, unit
from step_directions import measure


class DirectionTests(unittest.TestCase):
    def test_soft_nonsymmetric_pair(self):
        a = csr_matrix([[0.0, -2.0], [0.03, 0.0]])
        guess = np.array([1.0, 1.0])
        steps, v, u = iterate(a, guess, np.array([-1.0, 0.0]))
        self.assertAlmostEqual(steps[-1]["sigma_kn_m"], 0.03)
        np.testing.assert_allclose(v, [-1.0, 0.0], atol=1e-11)
        np.testing.assert_allclose(u, [0.0, -1.0], atol=1e-11)
        self.assertLess(steps[-1]["left_relative"], 1e-12)

    def test_sign_and_norm(self):
        u = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, -4.0]])
        x = np.array([3.0, -4.0])
        data = measure(u, x, np.ones(2), -unit(x))
        self.assertEqual(data["max_node"], 1)
        self.assertEqual(data["nodes_for_90pct_squared"], 1)
        self.assertAlmostEqual(data["cosine_to_first"], -1.0)
        with self.assertRaises(ValueError):
            measure(2 * u, x, x, unit(x))
        with self.assertRaises(ValueError):
            unit(np.zeros(2))

    def test_seed_selection_and_tie(self):
        ref = {"relative_force_residual": 4.0, "maximum_material_partitions": 2}
        data = {
            "winner": 3,
            "minimum": 1.0,
            "samples": [
                {
                    "eighths": k,
                    "allocated": 2,
                    "maximum": 2,
                    "sum": POINTS + 1,
                    "allocated_sum": POINTS + 1,
                    "norm_m": k * 0.125,
                    "force": 1.0 if k in (2, 3) else 4.0,
                }
                for k in range(8, -1, -1)
            ],
        }
        self.assertEqual(initial_screen(data, ref)["eighths"], 3)
        with self.assertRaisesRegex(ValueError, "selection"):
            initial_screen(data | {"winner": 2}, ref)
        data["samples"][2]["norm_m"] = 0.7
        with self.assertRaisesRegex(ValueError, "predictor displacement"):
            initial_screen(data, ref)
