"""Local identities behind the work reduction and P8 attribution."""

import unittest

import numpy as np
from active_contact import active, correction, inspect, solve
from secant import advance, secant


class ContactWork(unittest.TestCase):
    def test_secant_across_yield(self):
        rng = np.random.default_rng(142)
        x, y = rng.normal(size=(2, 320, 3))
        x[:, 2] = -abs(x[:, 2]) - 0.001
        y[:, 2] = -abs(y[:, 2]) - 0.001
        old, other = rng.normal(size=(2, len(x), 2))
        x[:3, :2] = old[:3]
        y[:2, :2] = other[:2]
        y[3:15] = x[3:15]
        other[3:15] = old[3:15]
        a, _, ta = advance(x, old)
        b, _, tb = advance(y, other)
        change = x - y
        change[:, :2] -= old - other
        matrix = secant(ta, tb)
        np.testing.assert_allclose(matrix, secant(tb, ta), rtol=0, atol=2e-15)
        np.testing.assert_allclose(
            np.einsum("nij,nj->ni", matrix, change),
            a - old - b + other,
            rtol=0,
            atol=4e-15,
        )
        x[0, 2] = 0
        with self.assertRaises(ValueError):
            advance(x, old)

    def test_mask(self):
        controls = np.stack([np.eye(25)[i : i + 15] for i in (0, 1, 2)])
        jump = np.zeros((25, 3))
        jump[:, 2] = -2
        jump[0, 0] = 3
        np.testing.assert_array_equal(
            active(controls, jump, np.array([False, False, True])), [True, False, True]
        )
        jump[1, 2] = 0
        with self.assertRaises(ValueError):
            active(controls, jump, np.zeros(3, bool))

    def test_jacobian(self):
        h = np.eye(25)
        w = np.arange(25, dtype=float) / 25
        u = np.tile([3.0, 0.0, -1.0], 25)
        u[:3] = [0, 0, -1]
        slip = np.full((25, 2), 0.5)
        _, _, D = correction(h, w, u, slip)
        v = np.linspace(-1, 1, 75)
        delta = 1e-5
        high = correction(h, w, u + delta * v, slip)[1]
        low = correction(h, w, u - delta * v, slip)[1]
        np.testing.assert_allclose(
            D @ v, (high - low) / (2 * delta), rtol=1e-8, atol=1e-10
        )

    def test_sticking_split_and_audit(self):
        reduced, stats = solve("minus", 3, 832)
        complete, full = solve("minus", 3, 832, all_cells=True)
        self.assertLess(stats[:, 3].sum(), full[:, 3].sum())
        np.testing.assert_allclose(reduced, complete, rtol=0, atol=2e-15)
        self.assertLess(max(inspect(reduced, "minus", 3)), 1e-10)
        reduced[-1, 100:500] += 1e-7
        with self.assertRaises((AssertionError, ValueError)):
            inspect(reduced, "minus", 3)
