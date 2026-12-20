"""Test the tangent independently of the archived full-cycle histories."""

import unittest

import numpy as np
from cycle import KN, KT, count_steps, linearize, material, tangential


class CrossingMaterial(unittest.TestCase):
    def test_slip_close_open(self):
        rng = np.random.default_rng(1512)
        start = rng.normal(size=(100, 3))
        end = rng.normal(size=start.shape)
        elastic = rng.normal(size=(len(start), 2)) * 0.25
        elastic[start[:, 2] >= 0] = 0.0
        n = count_steps(start, end, 0.58)
        self.assertGreater(max(n), 2)
        u, J = tangential(start, end, elastic, n)
        q = material(start, end, elastic * KT, n)[0]
        np.testing.assert_allclose(KT * u, q[:, :2], rtol=1e-11, atol=1e-9)
        np.testing.assert_array_equal(u[end[:, 2] > 0], 0.0)
        v = rng.normal(size=end.shape)

        def action(y):
            return material(start, y, elastic * KT, n)[0][:, :2] / KT

        h = 1.0e-7
        np.testing.assert_allclose(
            (action(end + h * v) - action(end - h * v)) / (2 * h),
            np.einsum("ijk,ik->ij", J, v),
            rtol=1e-6,
            atol=1e-8,
        )

    def test_integrated_force(self):
        rng = np.random.default_rng(901)
        shape = np.eye(25)
        w = rng.random(25)
        start, end = rng.normal(size=(2, 25, 3))
        elastic = np.zeros((25, 2))
        step = 1.3
        n = count_steps(start, end, step)
        f, d = linearize(shape, w, end.ravel(), start, elastic, step)

        def reference(x):
            values = material(start, x, elastic * KT, n)[0]
            return (w[:, None] * (x - values / [KT, KT, KN])).ravel()

        np.testing.assert_allclose(reference(end), f, rtol=0, atol=1e-14)
        direction = rng.normal(size=end.shape)
        h = 1e-6
        np.testing.assert_allclose(
            (reference(end + h * direction) - reference(end - h * direction)) / (2 * h),
            d @ direction.ravel(),
            atol=1e-8,
        )

    def test_boundaries(self):
        x = np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, -1.0]])
        u, J = tangential(np.zeros_like(x), x, np.zeros((3, 2)), np.ones(3, int))
        self.assertTrue(np.all(u == 0) and np.isfinite(J).all())
        with self.assertRaises(ValueError):
            count_steps(x, x, 0)
