"""Check the two quadrature response bounds before taking their minimum."""

import unittest
from fractions import Fraction
from itertools import product
from types import SimpleNamespace

import numpy as np
from first_slip import ATTO
from jump_bounds import force_box
from patch_response import enclosure, paired_load_bound
from project_loads import projected_loads, split_row
from slip_transfer import ceil_root


def zero(*shape):
    return np.zeros(shape, object)


class ProjectLoads(unittest.TestCase):
    def test_common_moment_budget_per_patch(self):
        op = zero(25, 25)
        op[0, :2] = [10, 10]
        op[1, :2] = [12, 5]
        h = zero(15, 25)
        h[0, 0] = -3
        h[1, 1] = 4
        witness = ([(5, h)], Fraction(1, ATTO))
        prior = zero(25)
        prior[:2] = [3, 4]
        direct, split = projected_loads(op, 1, prior, Fraction(30, ATTO), witness)
        # Different maximizing rows of one patch cannot each receive weight five.
        self.assertEqual(direct[:2].tolist(), [70 + 200, 56 + 180])
        self.assertEqual(split[:2].tolist(), [370, 311])
        # Once the ball covers both caps, the split uses the patch bound alone.
        _, wide = projected_loads(op, 1, prior, Fraction(36, ATTO), witness)
        np.testing.assert_array_equal(direct, wide)

    def test_concentrated_support_and_exact_split(self):
        g = np.array([3, 4, 0], object)
        caps = np.array([100, 0, 0], object)
        self.assertEqual(split_row(g, caps, Fraction(1)).tolist(), [3, 0, 0])
        self.assertEqual(split_row(g, caps, Fraction(0)).tolist(), g.tolist())
        self.assertEqual(split_row(g, caps, Fraction(10001)).tolist(), [0, 0, 0])
        op = zero(25, 25)
        op[0, :2] = [3, 4]
        h = zero(15, 25)
        h[4, 0] = -100
        prior = zero(25)
        radius = Fraction(14, ATTO)
        witness = ([(1, h)], Fraction(1, ATTO))
        a, b = projected_loads(op, 1, prior, radius, witness)
        old = paired_load_bound(op, 1, prior, radius)
        self.assertEqual((old[0], a[0], b[0]), (50, 300, 30))

    def test_signed_perturbations_with_history_and_large_products(self):
        op = zero(25, 25)
        op[:3, :3] = np.array([[2, 5, 3], [7, 2, 1], [0, 5, 4]], object) * (10**52 + 1)
        prior = zero(25)
        prior[:3] = [1, 8, 3]
        h, k = zero(15, 25), zero(15, 25)
        h[:2, :3] = [[4, -1, 3], [-2, 3, -6]]
        k[:2, :3] = [[-2, 0, 7], [1, 5, -4]]
        witness = ([(3, h), (2, k)], Fraction(1, 3 * ATTO))
        # Signed multiples of a unit vector. The third moment can be on
        # the other face with its own independent orientation and sign.
        for i, j, t, a, b, c in product(
            (0, 1), (0, 1), (0, 1), (-1, 1), (-1, 1), (-1, 1)
        ):
            q = abs(a * h[i] + 2 * b * h[j] + 2 * c * k[t])
            radius = Fraction(ceil_root(2 * (q @ q)), 3 * ATTO)
            direct, split = projected_loads(op, 7, prior, radius, witness)
            old = paired_load_bound(op, 7, prior, radius)
            expected = op @ (q + 3 * prior)
            for upper in (direct, split, old):
                self.assertTrue(np.all(21 * upper >= expected))

    def test_complete_enclosure_uses_smallest_at_each_node(self):
        op = zero(25, 25)
        op[0, :2] = [3, 4]
        op[1, :2] = [7, 0]
        op[2, :2] = [0, 9]
        h = zero(15, 25)
        h[4, 0] = -100
        terms = {
            "center": zero(25),
            "prior": zero(25),
            "radius": Fraction(14, ATTO),
            "quadrature": ([(1, h)], Fraction(1, ATTO)),
        }
        audit = {}
        base = np.full(25, 1000, object)
        _, box, rate, count = enclosure(
            base,
            SimpleNamespace(apply=lambda x: x),
            SimpleNamespace(force=lambda x, *args: x),
            None,
            (0, 1),
            None,
            area_operator=lambda s, p: (op, 12),
            terms=terms,
            audit=audit,
        )
        self.assertEqual(audit["paired"][:3], [3, 6, 0])
        bound = np.array(
            [
                min(a, b, c)
                for a, b, c in zip(
                    audit["paired_ball"],
                    audit["paired_projected"],
                    audit["paired_split"],
                    strict=True,
                )
            ],
            object,
        )
        expected, q, n = force_box(bound, op, 12)
        np.testing.assert_array_equal(expected, box)
        self.assertEqual((rate, count), (q, n))

    def test_invalid_inputs(self):
        g = zero(25)
        caps = zero(25)
        for bad in (-1, True, 0.5):
            v = g.copy()
            v[4] = bad
            with self.assertRaisesRegex(ValueError, "invalid split"):
                split_row(v, caps, Fraction(10))
        for parts in (
            [],
            [(-1, zero(15, 25))],
            [(1, zero(15, 24))],
            [(2, zero(15, 25).astype(float))],
        ):
            with self.assertRaises(ValueError):
                projected_loads(
                    zero(25, 25), 1, g, Fraction(1, ATTO), (parts, Fraction(1, ATTO))
                )
