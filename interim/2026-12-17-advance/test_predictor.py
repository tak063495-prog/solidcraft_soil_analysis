"""Regression tests for the load path predictor on the original mesh."""

import unittest
from contextlib import redirect_stdout
from io import StringIO
from types import SimpleNamespace

import numpy as np
from recalculate import controls_for
from scipy.optimize import brentq
from scipy.sparse import csc_matrix
from sensitivity import F, Probe, gradients, plane, stress_map, yield_margin
from sweep import direction


class Derivative(unittest.TestCase):
    def test_stress_history_columns(self):
        trial = np.array(
            [
                [12.0, 14.0, 0.1, 13.0],
                [140.0, 35.0, 10.0, 75.0],
                [60.0, 90.0, 20.0, 15.0],
                [40.0, 35.0, 5.0, 150.0],
            ]
        )
        mapped, J = stress_map(trial)
        s, D, n = plane.return_map(trial, F)
        np.testing.assert_array_equal(mapped, s)
        np.testing.assert_allclose((J @ plane.CE)[:, :3], D, atol=1.0e-9)
        self.assertEqual(np.count_nonzero(yield_margin(trial) > 0), n)
        for col in range(4):
            h = 1.0e-5
            perturb = np.eye(4)[col] * h

            def evaluate(delta):
                return plane.return_map(trial + delta, F, tangent=False)[0]

            derivative = (evaluate(perturb) - evaluate(-perturb)) / (2 * h)
            np.testing.assert_allclose(derivative, J[:, :, col], atol=4.0e-9)

    def test_propagated_increment(self):
        # Two integration points share a displacement. The second step must
        # include the derivative of stress returned by the first step.
        m = SimpleNamespace(
            B=csc_matrix([[1.0], [0.0], [0.3], [0.1], [0.7], [-0.1]]),
            w=np.ones((2, 1)),
            load=np.array([200.0]),
        )
        m.BT = m.B.T
        m.stiffness = lambda D: Probe.stiffness(m, D)
        state = SimpleNamespace(hist=[np.zeros(1)], stress=np.zeros((2, 4)))

        def solve(levels):
            u = []
            s = state.stress
            for q in levels:

                def step(dx, s=s, q=q):
                    t = s + (m.B @ np.array([dx])).reshape(-1, 3) @ plane.CE.T
                    new = plane.return_map(t, F, tangent=False)[0]
                    return new, (m.BT @ new[:, :3].reshape(-1))[0] - q * m.load[0]

                dx = brentq(lambda x: step(x)[1], 0.0, 0.01, xtol=1.0e-16)
                s = step(dx)[0]
                u.append(dx + (u[-1] if u else 0.0))
            return np.array(u).reshape(-1, 1)

        levels = np.array([0.32, 0.6, 0.79])
        with redirect_stdout(StringIO()):
            du, _ = gradients(m, state, levels, solve(levels), 0)
            local, _ = gradients(m, state, levels, solve(levels), 0, incremental=True)
        np.testing.assert_array_equal(np.cumsum(local, axis=0), du)
        for col in range(3):
            h = 1.0e-5
            d = h * np.eye(3)[col]
            reference = (solve(levels + d) - solve(levels - d)) / (2 * h)
            np.testing.assert_allclose(du[:, :, col], reference, atol=1.0e-11)

    def test_terminal_constraint(self):
        g = np.array([8.0, 2.0, -4.0])
        v = direction(g, {"61": 3.0, "62": -5.0}, 60)
        self.assertEqual(g @ v, 0)
        np.testing.assert_array_equal(v, [3.0, -5.0, 3.5])
        for idx in (60, 63):
            with self.assertRaises(ValueError):
                direction(g, {str(idx): 1}, 60)
        with self.assertRaises(ValueError):
            direction(np.zeros(2), {"61": 1}, 60)

    def test_reject_nonmonotone_or_changed_prefix(self):
        levels = np.array([0.05, 0.09, 0.14, 0.18])
        for spec in [
            (1, {"2": -1}, 0.05),
            (1, {"2": 1}, 0.025),
            (2, {"2": 1}, 0.01),
            (1, {"4": 1}, 0.01),
            (1, {"3": np.nan}, 0.002),
        ]:
            with self.assertRaises(ValueError):
                controls_for(levels, [(*spec, "total")])
        a, sequence = controls_for(levels, [(1, {"2": 1.0}, 0.01, "total")])
        self.assertEqual(a, 1)
        np.testing.assert_allclose(sequence, [0.05, 0.10, 0.14])
        self.assertEqual(levels[1], 0.09)
