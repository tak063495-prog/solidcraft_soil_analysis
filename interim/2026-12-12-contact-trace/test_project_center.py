"""Signed jumps in the constant term of the local contact problem."""

import unittest
from fractions import Fraction
from itertools import product

import numpy as np
from chain_bounds import ATTO, K, Response, Support, up
from direction_balance import compliance, geometry, sources
from patch_moments import WEIGHT_DEPTH, coefficients
from project_center import controls, jumps, projected


def fixture(cells):
    ids = np.array([range(15), range(10, 25)])
    layout = np.arange(25), np.arange(25, 50), ids
    support = Support(ids)
    support.cells = cells
    for face, loc in cells:
        h, _ = coefficients(WEIGHT_DEPTH, loc)
        b = abs(h).max(axis=0)
        support.weights[np.ix_(ids[face], ids[face])] += np.outer(b, b)
    return support, np.arange(750) < 600, layout


class ProjectCenter(unittest.TestCase):
    def test_one_cell_each_nodal_bound_from_bernstein_means(self):
        # On a leaf each degree-four Bernstein polynomial has average 1/15.
        for face, loc in ((0, 13), (1, 40217)):
            support, free, layout = fixture({(face, loc)})
            v = np.zeros((200, 3), object)
            n = 10**11
            v[:25] = [3 * n, 4 * n, -2 * n]
            h, unit = coefficients(WEIGHT_DEPTH, loc)
            exact = np.zeros(25, object)
            exact[layout[2][face]] = up(
                K * 8 * n * abs(h).sum(axis=0), 2 * 4**WEIGHT_DEPTH * 15 * unit
            )
            actual = projected(
                support, free, layout, (v.ravel(), ATTO, 0), depth=WEIGHT_DEPTH
            )
            np.testing.assert_array_equal(actual, exact)

    def test_common_translation_cancels(self):
        support, free, layout = fixture({(0, 0), (0, 1), (1, 0)})
        guess = np.tile(np.array([10**10, 8, -6], object), 200)
        old = support.force(abs(guess), free, *layout[:2])
        actual = projected(support, free, layout, (guess, ATTO, 0))
        self.assertGreater(max(old), 0)
        self.assertEqual(max(actual), 0)
        self.assertGreater(max(projected(support, free, layout, (guess, ATTO, 1))), 0)

    def test_constant_jump_encloses_exact_integral(self):
        # The sum of |N_i| is >=1 on every point by partition of unity.
        cells = {(0, i) for i in range(61)} | {(1, 13)}
        support, free, layout = fixture(cells)
        field = np.zeros((200, 3), object)
        n = 10**9
        field[:25] = np.array([3 * n, 4 * n, -2 * n], object)
        bound = projected(support, free, layout, (field.ravel(), ATTO, 0))
        self.assertGreaterEqual(
            sum(bound) * 2 * 4**WEIGHT_DEPTH, K * len(cells) * 8 * n
        )
        for direction in (-1, 1):
            other = projected(
                support, free, layout, (field.ravel() * direction * 17, ATTO * 17, 0)
            )
            np.testing.assert_array_equal(other, bound)

    def test_pointwise_pads_include_all_corner_signs(self):
        h = np.eye(15, dtype=int).astype(object)
        h[0, :2] = [3, -4]
        a = np.zeros((15, 3), object)
        a[:2] = [[21, -5, 10], [15, 2, -3]]
        e = np.full((15, 3), 2, object)
        bound = controls(h, a, e)[0]
        for choice in product((-2, 2), repeat=6):
            x, y, z = h[0, :2] @ (a[:2] + np.array(choice, object).reshape(2, 3))
            self.assertGreaterEqual(2 * bound - 3 * abs(z), 0)
            self.assertGreaterEqual((2 * bound - 3 * abs(z)) ** 2, 4 * (x * x + y * y))

    def test_random_field_precedes_pointwise_triangle_bound(self):
        rng = np.random.default_rng(851)
        cells = {(0, 0), (1, 2), (0, 797), (1, 16559), (1, 65535)}
        support, free, layout = fixture(cells)
        for _ in range(4):
            guess = rng.integers(-(10**12), 10**12, size=600).astype(object)
            signed = guess, 13 * ATTO, 7
            old = support.force(up(abs(guess) * ATTO, signed[1]) + 7, free, *layout[:2])
            actual = projected(support, free, layout, signed)
            self.assertTrue(
                np.all(actual >= 0) and np.all(actual <= old) and np.any(actual < old)
            )

    def test_verified_displacement_on_c02_stiffness(self):
        g = geometry()
        layout = sources(g, "plus")[3:6]
        response = Response(*compliance(g, layout))
        values = np.zeros(600, object)
        values[9] = 1
        data = values, 10**10, Fraction(1, 10**10), 1
        center, loads, signed = response.signed_defect(data)
        np.testing.assert_array_equal(center + loads, response.defect(data))
        guess, unit, solve = signed
        np.testing.assert_array_equal(center, up(abs(guess) * ATTO, unit) + solve)
        support = Support(layout[2])
        support.cells = {(0, 1), (1, 1)}
        bound = projected(support, np.isnan(g.constraint), layout, signed)
        self.assertTrue(max(bound) > 0 and min(bound) >= 0)

    def test_preconditions(self):
        support, free, layout = fixture({(0, 12)})
        a = np.zeros(600, object)
        for args in ((a, 0, 0), (a, 1, -1), (a[1:], 1, 0), (a.astype(float), 1, 0)):
            with self.assertRaises(ValueError):
                jumps(free, layout, args)
        with self.assertRaises(ValueError):
            projected(support, free, (*layout[:2], layout[2][::-1]), (a, 1, 0))
