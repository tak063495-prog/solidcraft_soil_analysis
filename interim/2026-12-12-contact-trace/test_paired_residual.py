"""Independent checks of paired force cross terms and strict classification."""

import unittest
from fractions import Fraction
from itertools import product

import numpy as np
from branch_integral import both_projections, combine
from chain_balance import describe
from first_slip import ATTO, dual
from paired_residual import cross_bounds, difference, refine_cross, tighten
from slip_transfer import ceil_root


class PairedResidual(unittest.TestCase):
    def setUp(self):
        self.free = np.arange(750) < 600
        self.layout = np.arange(25), np.arange(25, 50)
        self.values = np.zeros(600, object)
        self.prior = np.zeros(25, object)
        self.h = np.zeros((15, 25), object)
        self.weight = Fraction(1, ATTO)

    def bound(self, radius, parts):
        result = self.values, ATTO, Fraction(radius, ATTO), Fraction(1)
        desc = describe(result, self.prior)
        return tighten(
            desc, result, self.free, self.layout, self.prior, [(parts, self.weight)]
        )

    def test_opposite_pairs_and_common_motion(self):
        self.values[0:3] = [3, 4, 70]
        self.values[75:78] = [-3, -4, 4]
        self.values[4] = self.values[79] = 11
        self.prior[:2] = [5, 10]
        self.h[0, 0] = 2
        diff = difference(self.values, self.free, self.layout)
        self.assertEqual(diff[0].tolist(), [6, 8])
        self.assertEqual(diff[1].tolist(), [0, 0])
        terms = cross_bounds(diff, ATTO, self.prior, [(3, self.h)], self.weight)
        self.assertEqual([v * ATTO**2 for v in terms], [50, 60, 60])

    def test_collinear_errors_can_attain_all_three_bounds(self):
        self.values[0] = 3
        self.values[75] = -3
        self.prior[0] = 5
        self.h[8, 0] = -2
        r = self.bound(3, [(1, self.h)])
        # The load difference on one side can attain 3+5+2=10.
        self.assertEqual(r["mixed_upper"], 15)
        self.assertGreaterEqual(r["upper"] ** 2, 2 * 10**2)
        self.assertEqual(r["upper"], min(r["sum_upper"], 15))

    def test_orthogonal_support_and_threshold(self):
        self.values[2] = 60_000_000
        self.h[0, 1] = 1
        self.prior[0] = 30_000_000
        r = self.bound(50_000_000, [(30_000_000, self.h)])
        self.assertGreater(r["sum_upper"], 10**8)
        self.assertLess(r["mixed_upper"], 10**8)
        self.assertEqual(r["status"], "below")
        self.prior[0] = 0
        r = self.bound(80_000_000, [(50_000_000, self.h)])
        self.assertEqual(r["upper"], 10**8)
        self.assertEqual(r["status"], "unresolved")

    def test_two_components_and_restricted_test_functions(self):
        self.h[:3, :2] = [[3, -4], [5, 1], [-2, 7]]
        self.prior[:2] = [4, 7]
        diff = np.zeros((25, 2), object)
        diff[:2] = [[8, -1], [-3, 2]]
        terms = cross_bounds(diff, 7, self.prior, [(10, self.h)], Fraction(1, 11))
        # Two different controls each receive part of the same error budget.
        for i, j in product(range(3), repeat=2):
            for x, y, z, w in product((-1, 1), repeat=4):
                q = np.outer(self.h[i], [3 * x, 4 * y]) + np.outer(
                    self.h[j], [4 * z, 3 * w]
                )
                for u, v in product((-1, 1), repeat=2):
                    h = np.zeros_like(q)
                    h[:2] = [[3 * u, 2 * v], [4 * v, 5 * u]]
                    actual = (
                        Fraction(abs((diff * h).sum()), 7 * ATTO),
                        Fraction(abs((diff * q).sum()), 7 * 11),
                        Fraction(2 * abs((h * q).sum()), 11 * ATTO),
                    )
                    for t, b in zip(actual, terms, strict=True):
                        self.assertLessEqual(t, b)

    def test_fine_witness_covers_projected_errors_and_negative_rounding(self):
        indices = np.array([range(15), range(10, 25)])

        # Restrict one path per face, including five levels of transpose rounding.
        def branch(leaf):
            for i in range(5):
                children = [None] * 4
                children[i % 4] = leaf
                leaf = (2, children)
            return leaf

        roots = [branch(0), branch(1)]
        answers = []
        for k in (1, 2):
            n = 10**15 + k
            m = np.zeros((2, 15), object)
            m[:, k] = [3 * n, -4 * n]
            answers.append((1, 5 * n, m))
        rows = [combine(r, answers) for r in roots]
        witness = []
        both_projections(roots, answers, rows, indices, witness=witness)
        parts, coefficient = witness[0]
        self.assertEqual(len(parts), 4)
        center, den, _ = dual(rows, indices)
        # Align both the center difference and history error with the projected load.
        diff = center.copy()
        prior = np.array([ceil_root(x * x + y * y) for x, y in center], object)
        _, cq, hq = cross_bounds(diff, den, prior, parts, coefficient)
        norm2 = sum((center * center).flat)
        self.assertGreaterEqual(cq, Fraction(norm2, den**2))
        self.assertGreaterEqual(hq, Fraction(2 * norm2, den * ATTO))
        with self.assertRaisesRegex(ValueError, "empty witness"):
            both_projections(roots, answers, rows, indices, witness=witness)

    def test_ball_describes_quadrature_even_if_one_patch_bound_is_loose(self):
        self.h[4, 0] = -100
        self.values[0] = 3
        self.prior[:2] = [3, 4]
        w = ([(1, self.h)], self.weight)
        diff = difference(self.values, self.free, self.layout)
        prior_terms = cross_bounds(diff, ATTO, self.prior, *w)
        r = Fraction(14, ATTO)
        parts = refine_cross(prior_terms, diff, ATTO, self.prior, r, w)
        self.assertEqual([p * ATTO**2 for p in prior_terms], [9, 300, 600])
        self.assertEqual([p * ATTO**2 for p in parts], [9, 30, 60])
        result = (self.values, ATTO, r, Fraction(1))
        desc = describe(result, self.prior)
        old = tighten(desc, result, self.free, self.layout, self.prior, [w])
        refined = tighten(
            desc, result, self.free, self.layout, self.prior, [w], refine=True
        )
        self.assertEqual(refined["patch_mixed_upper"], old["mixed_upper"])
        self.assertEqual(refined["upper"], 22)
        self.assertLess(refined["upper"], old["upper"])

    def test_cross_bounds_enclose_signed_load_vectors_on_both_faces(self):
        diff = np.zeros((25, 2), object)
        diff[:3] = [[3, 4], [-4, 2], [2, 5]]
        self.prior[:3] = [5, 5, 5]
        self.h[0, :3] = [3, -4, 5]
        self.h[1, :3] = [-1, -3, 2]
        second = self.h.copy()
        second[0, :3] = [2, 0, -4]
        w = ([(5, self.h), (5, second)], self.weight)
        raw = cross_bounds(diff, ATTO, self.prior, *w)
        for i, x, y, z in product((0, 1), (-1, 1), (-1, 1), (-1, 1)):
            q = np.outer(self.h[i], [3 * x, 4 * y]) + np.outer(
                second[0], [4 * z, -3 * x]
            )
            h = np.zeros_like(q)
            h[:3] = [[3 * z, 4 * y], [4 * x, 3 * z], [5 * y, 0]]
            r = Fraction(ceil_root(2 * sum((q * q).flat)), ATTO)
            new = refine_cross(raw, diff, ATTO, self.prior, r, w)
            for val, hi, old in zip(
                (abs((diff * h).sum()), abs((diff * q).sum()), 2 * abs((h * q).sum())),
                new,
                raw,
                strict=True,
            ):
                self.assertLessEqual(val, hi * ATTO**2)
                self.assertLessEqual(hi, old)

    def test_invalid_layout_projection_and_budget(self):
        for layout in (
            (self.layout[0], self.layout[0]),
            (self.layout[0], np.arange(200, 225)),
        ):
            with self.assertRaisesRegex(ValueError, "pairs"):
                difference(self.values, self.free, layout)
        with self.assertRaisesRegex(ValueError, "empty"):
            self.bound(1, [])
        with self.assertRaisesRegex(ValueError, "moment"):
            self.bound(3, [(-1, self.h)])
        with self.assertRaisesRegex(ValueError, "moment"):
            self.bound(3, [(1, self.h[:14])])
        self.prior[0] = -1
        with self.assertRaisesRegex(ValueError, "terms"):
            cross_bounds(np.zeros((25, 2), object), 1, self.prior, [], self.weight)
