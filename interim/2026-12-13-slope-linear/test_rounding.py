"""The accuracy control must preserve the originals and report both residuals."""

import unittest

import numpy as np
from late_linear import exact
from rounding import control, sweep
from scipy.sparse import csc_matrix, csr_matrix


class RoundingTest(unittest.TestCase):
    def test_only_applied_step_is_propagated(self):
        # First correction is 0.5 ulp, which rounds back to one. Subtracting
        # the unrounded correction would give the second variable half its value.
        a = csc_matrix([[1.0, 1.0], [1.0, 0.0]])
        x = np.array([1.0, 0.0])
        r = np.array([2.0**-52, 0.0])
        y = sweep(a, x, r, reverse=False)
        np.testing.assert_array_equal(y, [1.0, 2.0**-52])
        np.testing.assert_array_equal(x, [1.0, 0.0])
        np.testing.assert_array_equal(r, [2.0**-52, 0.0])

    def test_direction_and_exact_reduction(self):
        a = csr_matrix([[1.0, 1.0], [1.0, 0.0]])
        b = np.array([2.0, 1.0])
        x = np.zeros(2)
        before, _, r = exact(a, b, x)
        left = sweep(a.tocsc(), x, r, reverse=False)
        right = sweep(a.tocsc(), x, r, reverse=True)
        np.testing.assert_array_equal(left, [1.5, 0.5])
        np.testing.assert_array_equal(right, [0.5, 2.0])
        for y in (left, right):
            rr, bb, _ = exact(a, b, y)
            self.assertLess(rr, bb)
        self.assertGreater(before, 0)

    def test_distinguish_cancellation(self):
        a = csr_matrix([[2.0**70, 1.0, -(2.0**70)], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        samples = control(a, np.ones(3), np.ones(3))["samples"]
        for entry in samples:
            self.assertTrue(entry["within_1e-10"])
            self.assertGreater(entry["double_ratio"], 0.5)
        self.assertEqual(samples[-1]["coordinates_changed"], 0)

    def test_identity(self):
        a = csr_matrix(np.eye(3))
        rows = control(a, np.array([1.0, 2.0, 3.0]))["samples"]
        self.assertEqual(len(rows), 5)
        self.assertTrue(all(x["upper_1e-18"] == 0 for x in rows))

    def test_bad_inputs(self):
        a = csc_matrix([[1.0, 0.0], [2.0, 0.0]])
        v = np.ones(2)
        for matrix, x, r in (
            (a, v, v),
            (a.tocsr(), v, v),
            (a, v, v[:1]),
            (a, v * np.inf, v),
        ):
            with self.assertRaises(ValueError):
                sweep(matrix, x, r, reverse=False)
