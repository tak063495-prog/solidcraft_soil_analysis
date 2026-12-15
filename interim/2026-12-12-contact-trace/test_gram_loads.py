"""Exact comparisons for the patch Gram bound with two tangential components."""

import unittest
from itertools import product

import numpy as np
from branch_integral import gram_square, integrate, tiled_rows
from chain_balance import solve


def estimate(parts):
    return sum((error * abs(h).max(axis=0) for error, h in parts), np.zeros(25, object))


def matrix(*rows):
    a = np.zeros((15, 25), object)
    for j, row in enumerate(rows):
        a[j, : len(row)] = row
    return a


class GramLoads(unittest.TestCase):
    def test_tiled_row_maxima_agree_before_outer_reduction(self):
        rng = np.random.default_rng(850)
        a = rng.integers(-12, 13, (13, 15, 25)).astype(np.int64)
        w = np.array([k**3 * 2**79 for k in range(len(a))], object)
        for rows in (a, a.astype(object) * 10**29):
            all_rows = rows.reshape(-1, 25)
            ref = (
                abs(all_rows @ all_rows.T)
                .reshape(13, 15, 13, 15)
                .max(axis=3)
                .astype(object)
                @ w
            )
            for tile in (1, 3, 7, 8, 32):
                np.testing.assert_array_equal(tiled_rows(rows, w, tile=tile), ref)
            parts = list(zip(w, rows.astype(object), strict=True))
            self.assertEqual(
                gram_square(parts, estimate(parts), count=None), w @ ref.max(axis=1)
            )
        for tile in (0, 65, True):
            with self.assertRaisesRegex(ValueError, "tile"):
                tiled_rows(a, w, tile=tile)

    def test_tiled_projection_above_original_capacity(self):
        x = matrix([3, 4])
        y = matrix([4, -3])
        parts = [(1, x)] * 67 + [(2, y)] * 70
        total = estimate(parts)
        exact = 25 * (67**2 + 140**2)
        self.assertEqual(gram_square(parts, total, count=None), exact)
        self.assertLess(exact, gram_square(parts, total))
        self.assertEqual(gram_square(parts[::-1], total, count=None), exact)

    def test_projection_preconditions(self):
        data = [np.zeros((2, 3, 15), object)]
        for depth, indices, gram in ((4, 1, True), (5, None, True), (5, 1, False)):
            with self.assertRaisesRegex(ValueError, "two projections"):
                integrate(
                    None,
                    data,
                    6,
                    11,
                    depth=depth,
                    indices=indices,
                    gram=gram,
                    compare=True,
                )
        with self.assertRaisesRegex(ValueError, "requires Gram"):
            solve(*([None] * 8), fine_projection=True)

    def test_rebuild_sticking_tree(self):
        from test_patch_loads import IDS

        data = [np.zeros((2, 3, 15), object)]
        data[0][:, 2] = 100
        old, bounds = integrate(None, data, 6, 11, indices=IDS, gram=True)
        new, (rebuilt, fine) = integrate(
            None, data, 6, 11, depth=5, indices=IDS, gram=True, compare=True
        )
        self.assertEqual(bounds, rebuilt)
        self.assertTrue(0 < fine[1] <= fine[0])
        for a, b in zip(old, new, strict=True):
            self.assertEqual(a[:2], b[:2])
            np.testing.assert_array_equal(a[2], b[2])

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
