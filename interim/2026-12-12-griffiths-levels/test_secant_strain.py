import unittest

import numpy as np
from secant_strain import maximum


class StrainComponents(unittest.TestCase):
    def setUp(self):
        self.mesh = {
            "nodes": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
            "tetrahedra": [[0, 1, 2, 3]],
        }

    def test_engineering_shear_and_normal_components(self):
        delta = np.zeros((4, 3))
        delta[1, 0] = 0.125
        delta[1, 1] = -0.25
        delta[2, 0] = -0.125
        delta[3, 2] = -0.0625
        result = maximum(self.mesh, delta, 0.125)
        self.assertEqual(result["strain_l1"], 0.5625)
        self.assertEqual(result["required"], 5)
        self.assertEqual(result["over_one_substep"], 1)

    def test_rigid_motion_and_invalid_values(self):
        delta = np.ones((4, 3))
        delta[2, 0] += 1
        delta[1, 1] -= 1
        result = maximum(self.mesh, delta, 1e-5)
        self.assertEqual(result["strain_l1"], 0)
        self.assertEqual(result["required"], 1)
        with self.assertRaises(ValueError):
            maximum(self.mesh, delta, 0)
        delta[0, 0] = np.nan
        with self.assertRaises(ValueError):
            maximum(self.mesh, delta, 1e-5)


if __name__ == "__main__":
    unittest.main()
