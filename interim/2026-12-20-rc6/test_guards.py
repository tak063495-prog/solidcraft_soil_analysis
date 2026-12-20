"""Directional derivatives of plane-strain return-map switches."""

import unittest

import numpy as np
from branches import common_direction, plane
from guards import imminent, limits, restrict


class GuardTests(unittest.TestCase):
    def test_gap_derivatives(self):
        rng = np.random.default_rng(346)
        t = np.array(
            [[100.0, 5.0, 23.0, 11.0], [40.0, 5.0, -6.0, 25.0], [20.0, 20.0, 0.3, 21.0]]
        )
        dt = rng.normal(size=(len(t), 4, 3))
        v = np.array([-0.3, 0.48, 0.11])
        h = 1e-5
        plus = limits(t + h * (dt @ v), dt, plane, 1.35)
        minus = limits(t - h * (dt @ v), dt, plane, 1.35)
        for (value, jac), (a, _), (b, _) in zip(
            limits(t, dt, plane, 1.35), plus, minus, strict=True
        ):
            good = np.isfinite(value)
            self.assertGreaterEqual(good.sum(), 2)
            np.testing.assert_allclose(
                (a[good] - b[good]) / (2 * h), jac[good] @ v, rtol=1e-6, atol=1e-7
            )

    def test_first_forward_switch_only(self):
        changes = [
            (
                np.array([-0.2, 0.1, 1.0, 0.5]),
                np.array([[-2.0, 0.0], [-1.0, 0.0], [-5.0, 0.0], [0.0, 0.0]]),
            )
        ]
        hit = imminent(changes, np.array([1.0, 0.0]), {})
        self.assertEqual(hit[:3], (0.1, 0, 1))
        second = imminent(changes, np.array([1.0, 0.0]), {(0, 1)})
        self.assertEqual(second[:3], (0.2, 0, 2))

    def test_restricted_control(self):
        a = np.array([1.0, 2.0, 0.0])
        g = [np.array([1.0, -1.0, 0.0])]
        d = restrict(np.eye(3), [a], g, common_direction)
        np.testing.assert_allclose(d, [1 / 3, 1 / 3, 0], atol=1e-12)
        self.assertAlmostEqual(a @ d, 1)
        self.assertAlmostEqual(g[0] @ d, 0)
        self.assertIsNone(
            restrict(np.eye(2), [[1.0, 2.0]], list(np.eye(2)), common_direction)
        )
