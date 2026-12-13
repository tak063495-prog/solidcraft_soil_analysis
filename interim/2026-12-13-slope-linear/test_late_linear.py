"""Exact residual controls, including loss of a term in floating summation."""

import unittest
from fractions import Fraction

import numpy as np
from late_linear import assess, exact, integer, read_system, solve
from scipy.sparse import csr_matrix


def raw(a, b):
    return (
        a.indptr.astype("<u8").tobytes()
        + a.indices.astype("<u8").tobytes()
        + a.data.astype("<f8").tobytes()
        + b.astype("<f8").tobytes()
    )


class LinearTest(unittest.TestCase):
    def test_exact_dot_after_cancellation(self):
        a = csr_matrix([[2.0**70, 1.0, -(2.0**70)], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        x = np.ones(3)
        r, _ = assess(a, x, x)
        self.assertEqual(r["upper_1e-18"], 0)
        self.assertTrue(r["within_1e-10"])
        self.assertGreater(r["double_ratio"], 0.5)

    def test_nonzero_residual_below_ulp(self):
        b = np.ones(2)
        x = np.array([1.0, 2.0**-79])
        a = csr_matrix([[1.0, 1.0], [1.0, -1.0]])
        rr, bb, d = exact(a, b, x)
        self.assertEqual(Fraction(rr, bb), Fraction(1, 2**158))
        np.testing.assert_array_equal(d, [-(2.0**-79), 2.0**-79])
        row, _ = assess(a, b, x)
        self.assertEqual(row["upper_1e-18"], 1)

    def test_exponents_and_subnormals(self):
        values = np.array([0.0, -3.5, 2.0**-1074, 2.0**340])
        nums, e = integer(values)
        self.assertEqual(
            [Fraction(int(n)) * Fraction(2) ** e for n in nums],
            list(map(Fraction, values)),
        )

    def test_direct_control(self):
        a = csr_matrix([[2.0, 1.0], [1.0, 3.0]])
        data = raw(a, np.array([1.0, 2.0]))
        result = solve(*read_system(data, 2, 4))
        self.assertEqual(len(result["samples"]), 3)
        self.assertTrue(all(r["within_1e-10"] for r in result["samples"]))

    def test_input_checks(self):
        a = csr_matrix([[2.0, 1.0], [1.0, 3.0]])
        b = np.ones(2)
        data = raw(a, b)
        for bad in (
            data[:-1],
            raw(a, b * 0),
            raw(a, b * np.nan),
            data[:24] + bytes(16) + data[40:],
            data[:24] + bytes([255]) * 8 + data[32:],
        ):
            with self.assertRaises(ValueError):
                read_system(bad, 2, 4)
