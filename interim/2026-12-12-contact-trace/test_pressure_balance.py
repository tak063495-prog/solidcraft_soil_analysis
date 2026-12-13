import unittest

import numpy as np
from pressure_balance import Seam, partitions
from pressure_tangent import KT, difference, local_derivative, tangent
from traction_rule import grid_rule


class ContactTangentTests(unittest.TestCase):
    def test_flat_return_map_and_tangent(self):
        # Compare only away from contact and friction switches.
        a = (
            np.array([[0.0, 0.0, z] for z in [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0, -1.0]])
            * 1e-4
        )
        b = (
            np.array(
                [
                    [0.1, 0.2, -1.0],
                    [2.0, 1.0, -1.0],
                    [0.5, 0.2, 1.0],
                    [0.3, 0.1, -0.7],
                    [5.0, 2.0, -0.5],
                    [1.0, 1.0, 2.0],
                    [3.0, 4.0, -2.0],
                ]
            )
            * 1e-4
        )
        n = np.array([1] * 6 + [4])
        q = np.array(
            [
                [2.0, 3.0],
                [8.0, -2.0],
                [3.0, 2.0],
                [0.0, 0.0],
                [0.0, 0.0],
                [0.0, 0.0],
                [1.0, 2.0],
            ]
        )
        analytic = local_derivative(a, b, q, n)
        fd = difference(a, b, q, n, h=2e-10)
        np.testing.assert_allclose(analytic, fd, rtol=1e-7, atol=2e-3)
        np.testing.assert_array_equal(analytic[[2, 5]], 0.0)
        np.testing.assert_array_equal(analytic[0, :, :2], KT * np.eye(2))
        self.assertNotEqual(analytic[1, 0, 2], 0.0)

    def test_partition_limits(self):
        old = np.zeros((4, 3))
        b = old.copy()
        b[:, 0] = [0.0, 5e-5, np.nextafter(5e-5, 1.0), 1.2e-4]
        np.testing.assert_array_equal(partitions(old, b), [1, 1, 2, 3])

    def test_nonsymmetric_assembled_tangent(self):
        ix = np.stack([np.arange(15), np.arange(10, 25)])
        shape, w = grid_rule(0, ix)
        a = np.zeros((len(w), 2, 3))
        a[:] = np.array([[2.0, 6.0, -3.0], [6.0, 10.0, 7.0]])
        gram = (shape.T * w) @ shape
        jac = tangent(np.eye(75), shape, w, a, gram)
        expected = np.kron(gram, np.vstack((a[0], [0.0, 0.0, 1e6]))) + np.eye(75)
        np.testing.assert_allclose(jac, expected, rtol=1e-12, atol=1e-11)
        self.assertFalse(np.allclose(jac, jac.T))

    def test_trial_keeps_committed_history(self):
        ix = np.stack([np.arange(15), np.arange(10, 25)])
        shape, w = grid_rule(0, ix)
        seam = Seam(shape, w, ix)
        x = np.tile([1e-5, 0.0, -4.0e-5], (25, 1))
        gram = (shape.T * w) @ shape
        stiff = np.eye(75) * 1e5
        mat = stiff + np.kron(gram, np.diag([KT, KT, 1.0e6]))
        expected = np.linalg.solve(mat, stiff @ x.ravel())
        result = seam.advance(stiff, x.ravel(), 10.0, x)
        np.testing.assert_allclose(result[0].ravel(), expected, rtol=0, atol=1e-14)
        self.assertGreater(result[4], 0)
        self.assertFalse(seam.old.any() or seam.tau.any() or seam.slip.any())


if __name__ == "__main__":
    unittest.main()
