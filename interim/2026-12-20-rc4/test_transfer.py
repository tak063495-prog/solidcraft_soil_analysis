"""Integer transfer bounds and load-path predictor invariants."""

import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
from advance_limit import bundle_direction
from transport_response import B, clipped_transfer


class TestTransfer(unittest.TestCase):
    def test_scalar_exact_force_and_transport(self):
        # Use weights 3 and 4 with both component bounds equal to 3.
        # The first term is independent and must not be scaled by the box.
        ops = np.zeros((9, 1, 1), object)
        ops[1, 0, 0] = B
        ops[2, 0, 0] = 10
        ops[7, 0, 0] = 3
        ops[8, 0, 0] = 4
        for size, expected in ((1, 5), (3, 15), (5, 21), (20, 21)):
            actual = clipped_transfer(
                np.array([size], object), np.array([3], object), ops, 1, 7
            )
            self.assertEqual(actual.tolist(), [7 * 3 + expected])
        with self.assertRaises(ValueError):
            clipped_transfer(np.array([-1], object), np.array([3], object), ops, 1, 7)

    def test_two_controls(self):
        ops = np.zeros((9, 2, 2), object)
        ops[1, :, :] = B
        ops[2, :, :] = [[6, 1], [1, 6]]
        ops[7, :, :] = 3
        ops[8, :, :] = 4
        got = clipped_transfer(
            np.array([5, 5], object), np.array([3, 4], object), ops, 1, 1
        )
        self.assertEqual(got.tolist(), [3 + 21 + 5, 4 + 5 + 25])

    def test_recent_constraints(self):
        constraints = np.array(
            [[1.0, 2.0, 0.0, -1.0], [2.0, 4.0, 0.0, -2.0], [0.0, 0.0, 2.0, 1.0]]
        )
        result = bundle_direction(np.eye(4), constraints)
        np.testing.assert_allclose(result, [0.2, 0.4, -0.5, 1.0], atol=1e-12)
        np.testing.assert_allclose(constraints @ result, 0, atol=1e-12)
