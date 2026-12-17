import unittest

import numpy as np
from displacement import FM, measure, norms, up


class DifferenceTests(unittest.TestCase):
    def setUp(self):
        self.ix = np.array([range(15), range(10, 25)])
        self.layout = np.arange(25), np.arange(25, 50), self.ix

    def test_constant_and_exact_affine_mass(self):
        v = np.full((25, 3), 1, dtype=object)
        totals, den = norms(v, self.ix)
        self.assertEqual(list(totals), [den] * 3)
        # x = 4 lambda_1 on face 1. Its values at the shared nodes
        # need not match the second face in this local formula test.
        from normal_rational import POWERS, basis

        mass, unit = basis()[1]
        x = np.array([i for i, _, _ in POWERS], object)
        self.assertEqual(3 * (x @ mass @ x), 4 * unit)

    def test_jump_norm_and_common_translation(self):
        ref = np.zeros((50, 3))
        ref[:25, 2] = 1
        a = ref.copy()
        a[:25, 0] = 3
        a[:25, 2] += 4
        self.assertEqual(
            measure(a.ravel(), ref.ravel(), *self.layout),
            [5 * FM, 4 * FM, 3 * FM, 5 * FM, 5 * 10**9],
        )
        self.assertEqual(
            measure((ref + 2).ravel(), ref.ravel(), *self.layout),
            [up(12 * FM**2, 1), 0, 0, 0, 0],
        )

    def test_differencing_before_rounding(self):
        b = np.zeros((50, 3))
        b[:25, 0] = 1
        a = b.copy()
        a[25:, 0] = 2.0**-60
        self.assertEqual(float(a[0, 0] - a[25, 0]), 1.0)
        self.assertEqual(measure(a.ravel(), b.ravel(), *self.layout), [1, 0, 1, 1, 1])

    def test_zero_reference_is_not_a_pass(self):
        with self.assertRaises(ValueError):
            measure(np.ones(150), np.zeros(150), *self.layout)
        for x in range(28):
            q = up(x, 3)
            self.assertTrue(3 * q * q >= x and (not q or 3 * (q - 1) ** 2 < x))
