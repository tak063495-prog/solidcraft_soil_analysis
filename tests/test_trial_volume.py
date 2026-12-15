"""Volume of the deformed trial cells, independent quadrature and bounds."""

import math
import unittest
from fractions import Fraction as F
from itertools import combinations, permutations, product
from random import Random

from scripts.check_trial_volume import CUBIC, integrate
from scripts.trial_volume import (
    BOUND,
    coefficients,
    delta,
    measure,
    merge,
    render,
    state,
    transform,
    vector,
)


def mesh():
    points = [vector(x) for x in [(0, 0, 0), (3, 0, 0), (1, 2, 0), (1, 1, 2)]]
    for i, j in combinations(range(4), 2):
        points.append(
            tuple((a + b) / 2 for a, b in zip(points[i], points[j], strict=True))
        )
    return points


class VolumeTest(unittest.TestCase):
    def test_cubic_rule_integrates_all_barycentric_monomials(self):
        count = 0
        for powers in product(range(4), repeat=4):
            if sum(powers) > 3:
                continue
            actual = (
                sum(
                    w
                    * math.prod(
                        F(n, 12) ** k for n, k in zip(site, powers, strict=True)
                    )
                    for w, site in CUBIC
                )
                / 20
            )
            exact = F(
                6 * math.prod(map(math.factorial, powers)),
                math.factorial(3 + sum(powers)),
            )
            self.assertEqual(actual, exact)
            count += 1
        self.assertEqual(count, 35)

    def test_affine_fields_on_skew_tet_in_both_orientations(self):
        points = mesh()
        for order in permutations(range(4)):
            ids = list(order)
            for row in [ids, ids + [6, 9, 7, 5, 4, 8]]:
                rule = transform(points, ids, row)
                for law, ratio, linear in (
                    (lambda x, y, z: (10, -4, 15), 1, 0),
                    (lambda x, y, z: (7 * y, 0, 0), 1, 0),
                    (lambda x, y, z: (-x - y, x - y, 0), 1, -2),
                    (lambda x, y, z: (x, y, z), 8, 3),
                    (lambda x, y, z: (x / 3, -y / 2, z), F(4, 3), F(5, 6)),
                ):
                    u = [law(*p) for p in points]
                    cell = measure(rule, u)
                    self.assertEqual(cell, (2, 2 * ratio, 2 * linear, ratio, ratio))
                    self.assertEqual(integrate(points, u, row)[0], cell[1])

    def test_curved_displacement_and_bound_on_entire_element(self):
        points = mesh()
        ids = list(range(10))
        rule = transform(points, ids[:4], ids)
        rng = Random(2230)
        for _ in range(12):
            u = [[F(rng.randrange(-12, 13), 1000) for _ in range(3)] for _ in points]
            cell = measure(rule, u)
            expected, samples = integrate(points, u, ids)
            self.assertEqual(expected, cell[1])
            self.assertLessEqual(cell[3], min(samples))
            self.assertGreaterEqual(cell[4], max(samples))
            self.assertLessEqual(F(state(cell)[3], BOUND), cell[3])
            self.assertGreaterEqual(F(state(cell)[4], BOUND), cell[4])
            coeff = coefficients(list(rule[1](u)))
            self.assertEqual(len(coeff), 20)
            for i, value in enumerate(samples[-4:]):
                self.assertEqual(coeff[i, i, i], value)

    def test_nonconstant_j_has_cubic_term(self):
        pts = [vector(p) for p in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
        for i, j in combinations(range(4), 2):
            pts.append(tuple((a + b) / 2 for a, b in zip(pts[i], pts[j], strict=True)))
        # F=diag(1+x,1+y,1+z). Means of x, xy, xyz are 1/4, 1/20, 1/120.
        u = [[x * x / 2 for x in p] for p in pts]
        cell = measure(transform(pts, list(range(4)), list(range(10))), u)
        self.assertEqual(cell[1], F(1, 6) * (1 + F(3, 4) + F(3, 20) + F(1, 120)))
        self.assertEqual(cell[2], F(1, 8))

    def test_does_not_accept_a_fold_even_with_positive_mean(self):
        points = mesh()
        ids = list(range(10))
        rule = transform(points, ids[:4], ids)
        u = [(-x * x / 4, 0, 0) for x, y, z in points]
        integral, sites = integrate(points, u, ids)
        self.assertGreater(integral, 0)
        self.assertLess(min(sites), 0)
        with self.assertRaisesRegex(ValueError, "positive"):
            measure(rule, u)
        for factor in [0, -1, F(1, 2 * BOUND)]:
            with self.assertRaisesRegex(ValueError, "positive"):
                measure(rule, [((factor - 1) * x, 0, 0) for x, y, z in points])

    def test_totals_and_ppm_use_undeformed_volume(self):
        p = mesh()
        rule = transform(p, list(range(4)), list(range(10)))
        a = measure(rule, [(x, 0, 0) for x, y, z in p])
        b = measure(rule, [(x, y, 0) for x, y, z in p])
        self.assertEqual(merge([a, b]), (4, 12, 6, 2, 4))
        self.assertEqual(delta(a, b), [4000000, 2000000, 2000000, 2000000])
        self.assertEqual(delta(b, a), [-x for x in delta(a, b)])
        self.assertEqual(delta(a, a), [0] * 4)

    def test_invalid_inputs(self):
        points = mesh()
        points[7] = points[8]
        with self.assertRaisesRegex(ValueError, "midpoints"):
            transform(points, list(range(4)), list(range(10)))
        with self.assertRaisesRegex(ValueError, "vertices"):
            coefficients([])
        with self.assertRaisesRegex(ValueError, "29 stages"):
            render([])
