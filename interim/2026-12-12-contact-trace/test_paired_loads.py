"""Directed rounding of paired force balls and use in the contact enclosure."""

import unittest
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from chain_balance import ATTO, Response, compliance, geometry, sources
from chain_bounds import Support
from jump_bounds import force_box, paired_response
from patch_moments import operator
from patch_response import enclosure, paired_load_bound


class PairedBall(unittest.TestCase):
    def test_tight_rows(self):
        op = np.zeros((25, 25), object)
        op[0, :2] = [3, 4]
        op[1, :2] = [1, 1]
        prior = np.zeros(25, object)
        prior[:2] = [5, 9]
        # Radius sqrt(2) in the paired norm, so the second row attains
        # exactly 2 with a unit load at each pair.
        actual = paired_load_bound(op, 1, prior, Fraction(2, ATTO))
        self.assertEqual(actual.tolist(), [51 + 8, 14 + 2] + [0] * 23)
        actual = paired_load_bound(op, 2, prior, Fraction(2, ATTO))
        self.assertEqual(actual.tolist(), [30, 8] + [0] * 23)
        actual = paired_load_bound(op, 1, prior, Fraction(2 * ATTO + 1, ATTO**2))
        self.assertEqual(actual[1], 17)

    def test_large_integers(self):
        rng = np.random.default_rng(846)
        op = rng.integers(1, 99, size=(25, 25)).astype(object) * 10**65
        prior = rng.integers(0, 99, size=25).astype(object) * 10**9
        unit = 13**49
        for radius in (Fraction(0), Fraction(1, 2**39), Fraction(963, 57)):
            actual = paired_load_bound(op, unit, prior, radius)
            for row, b in zip(op, actual, strict=True):
                gap = b * unit - row @ prior
                target = (radius * ATTO) ** 2 * int(row @ row) / 2
                self.assertGreaterEqual(gap, 0)
                self.assertGreaterEqual(gap**2, target)
                if gap >= unit:
                    self.assertLess((gap - unit) ** 2, target)

    def test_reject_bad_input(self):
        a = np.eye(25, dtype=int).astype(object)
        v = np.full(25, 1, object)
        r = Fraction(1, ATTO)
        for args in (
            (-a, 2, v, r),
            (a, 2, -v, r),
            (a, 0, v, r),
            (a, 2, v, -r),
            (a, 2, v, float(r)),
            (a, 2, v[1:], r),
            (a, 2, v.astype(float), r),
            (a * 1.0, 2, v, r),
        ):
            with self.assertRaises(ValueError):
                paired_load_bound(*args)

    def test_entrywise_intersection(self):
        # The old estimate can be tighter at an individual node.
        old = np.arange(25).astype(object) * 3
        op = np.eye(25, dtype=int).astype(object)
        prior = np.full(25, 15, object)
        center = np.full(25, 2, object)
        log = {}
        args = (
            old,
            SimpleNamespace(apply=lambda x: x),
            SimpleNamespace(force=lambda e, *args: e),
            None,
            (0, 1),
            None,
        )
        e, box, rate, count = enclosure(
            *args,
            area_operator=lambda s, p: (op, 3),
            terms={"center": center, "prior": prior, "radius": Fraction(0)},
            audit=log,
        )
        expected, q, n = force_box(np.minimum(old, 7), op, 3)
        self.assertEqual(
            log, {"displacement": old.tolist(), "center": [2] * 25, "paired": [5] * 25}
        )
        np.testing.assert_array_equal(box, expected)
        np.testing.assert_array_equal(e, old + expected)
        self.assertEqual((rate, count), (q, n))
        signed = np.arange(25).astype(object) % 5
        terms = {
            "center": center,
            "prior": prior,
            "radius": Fraction(0),
            "projected": signed,
        }
        log = {}
        e, box, rate, count = enclosure(
            *args, area_operator=lambda s, p: (op, 3), terms=terms, audit=log
        )
        expected, q, n = force_box(
            np.minimum(old, np.minimum(center, signed) + 5), op, 3
        )
        np.testing.assert_array_equal(box, expected)
        self.assertEqual(log["unsigned_center"], center.tolist())
        self.assertEqual(log["projected_center"], signed.tolist())
        self.assertEqual(log["center"], np.minimum(center, signed).tolist())
        for bad in (-signed, signed[:24], signed.astype(float)):
            terms["projected"] = bad
            with self.assertRaisesRegex(ValueError, "projected center"):
                enclosure(*args, area_operator=lambda s, p: (op, 3), terms=terms)

    def test_actual_compliance_with_artificial_force(self):
        # Use the C-02 stiffness and a synthetic pair of full small patches.
        g = geometry()
        layout = sources(g, "plus")[3:6]
        response = Response(*compliance(g, layout))
        paired = paired_response(g, layout, response.verified)
        support = Support(layout[2])
        support.cells = {(face, i) for face in (0, 1) for i in range(64)}
        op, unit = operator(support, paired)
        values = np.zeros(600, object)
        values[5] = 1
        radius = Fraction(1, 10**9)
        data = values, 10**10, radius, 1
        center, loads = response.defect_parts(data)
        np.testing.assert_array_equal(center + loads, response.defect(data))
        zero = response.defect((values, 10**10, Fraction(0), 1))
        np.testing.assert_array_equal(center, zero)
        prior = np.arange(25).astype(object) * 10**6
        bound = paired_load_bound(op, unit, prior, radius)
        self.assertTrue(np.all(bound >= 0))
        self.assertTrue(np.any(bound > 0))
        self.assertTrue(np.all(bound * unit >= op @ prior))
