"""Quadratic schedule controls, kink handling and monotone replay."""

import unittest
from types import SimpleNamespace

import numpy as np
from branches import common_direction, slope, tail


class Branches(unittest.TestCase):
    def test_prescribed_margin(self):
        v = slope(np.array([6.0, -4.0, -2.0]))
        np.testing.assert_array_equal(v, [3.0, -2.0])
        with self.assertRaises(ValueError):
            slope(np.zeros(3))

    def test_two_opposing_sensitivities(self):
        # One direction alone gives descent on the other side of the kink.
        rows = np.array([[1.0, 2.0], [1.0, -2.0]])
        d = common_direction(np.eye(2), rows[:1])
        self.assertLess(rows[1] @ d, 0)
        y = common_direction(np.eye(2), rows)
        np.testing.assert_allclose(y, [1, 0], atol=1e-14)
        np.testing.assert_allclose(rows @ y, [1, 1], atol=1e-14)

    def test_redundant_and_impossible_conditions(self):
        h = np.diag([2.0, 1.0])
        d = common_direction(h, [[1, 1], [1, 1], [2, 2]])
        np.testing.assert_allclose(d, [1 / 3, 2 / 3], atol=1e-14)
        self.assertIsNone(common_direction(h, [[1, 0], [-1, 0]]))

    def test_constant_prefix_monotone_schedule(self):
        steps = np.arange(1, 17) / 16

        def read(q):
            s = SimpleNamespace(rows=[[v] for v in q], hist=np.arange(len(q)))
            return tail(s, 12)

        q, _ = read(steps)
        np.testing.assert_array_equal(q, steps[12:])
        for bad in (steps[:-1].tolist() + [1.01], [0.1], [0.05, 0.04], [0.05, 0.05]):
            with self.assertRaises(ValueError):
                read(bad)
