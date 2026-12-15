"""Exact comparisons for the patch Gram bound with two tangential components."""

import unittest
from itertools import product

import numpy as np
from branch_integral import gram_square
from chain_balance import solve


def estimate(parts):
    return sum((error * abs(h).max(axis=0) for error, h in parts), np.zeros(25, object))


def matrix(*rows):
    a = np.zeros((15, 25), object)
    for j, row in enumerate(rows):
        a[j, : len(row)] = row
    return a


class GramLoads(unittest.TestCase):
    def test_common_row_across_cross_terms(self):
        # Each pairwise maximum separately would give 7, and column
        # maxima separately give 8. One row can prefer only one axis.
        parts = [(1, matrix([1, 0], [0, 1])), (1, matrix([1, 0])), (1, matrix([0, 1]))]
        total = estimate(parts)
        self.assertEqual(total @ total, 8)
        self.assertEqual(gram_square(parts, total), 6)

    def test_signed_orthogonal_and_parallel(self):
        a = matrix([3, 4])
        b = matrix([4, -3])
        for h, target in ((b, 25 * (4 + 9)), (-b, 25 * (4 + 9)), (-a, 25 * 25)):
            parts = [(2, a), (3, h)]
            self.assertEqual(gram_square(parts, estimate(parts)), target)
        parts = [(1, matrix([1, 0], [0, -1]))]
        self.assertEqual(gram_square(parts, estimate(parts)), 1)

    def test_all_extreme_points_and_partial_budget(self):
        parts = [
            (5, matrix([3, 0], [0, -4])),
            (10, matrix([-4, -1], [1, 1])),
            (15, matrix([0, 1], [-1, 2])),
        ]
        total = estimate(parts)
        estimates = [gram_square(parts, total, count=n) for n in (1, 2, 3)]
        self.assertTrue(total @ total >= estimates[0] >= estimates[1] >= estimates[2])
        motions = ((-1, -3, 4), (1, 3, 4), (-1, 4, 3), (1, 4, 3))
        for choices in product(product((0, 1), motions), repeat=3):
            load = np.zeros((2, 25), object)
            for (w, h), (row, (sign, x, y)) in zip(parts, choices, strict=True):
                load += h[row] * np.array([[x], [y]], object) * (sign * w // 5)
            self.assertLessEqual(sum((load * load).flat), estimates[-1])

    def test_large_integer_products(self):
        for scale in (10**6, 10**9, 10**35):
            parts = [
                (2**110, matrix([3 * scale, 4 * scale])),
                (2**112, matrix([4 * scale, -3 * scale])),
            ]
            value = gram_square(parts, estimate(parts))
            self.assertIs(type(value), int)
            self.assertEqual(value, (2**220 + 2**224) * 25 * scale**2)

    def test_no_cross_terms_lost_at_capacity(self):
        a = matrix([1, 2, 3])
        parts = [(j, (-1) ** j * a) for j in range(151)]
        total = estimate(parts)
        self.assertEqual(gram_square(parts, total), 14 * sum(range(151)) ** 2)
        self.assertEqual(gram_square([], np.zeros(25, object)), 0)

    def test_rejected_inputs(self):
        parts = [(3, matrix([1]))]
        total = estimate(parts)
        for count in (False, 0, 129):
            with self.assertRaises(ValueError):
                gram_square(parts, total, count=count)
        for error, h in (
            (-1, matrix([1])),
            (3, matrix([1])[:10]),
            (3, matrix([0.1])),
            (3, matrix([2])),
        ):
            with self.assertRaises(ValueError):
                gram_square([(error, h)], total)
        with self.assertRaises(ValueError):
            gram_square(parts, total.astype(np.int64))
        with self.assertRaisesRegex(ValueError, "Gram projection"):
            solve(*([None] * 8), gram_loads=True)
