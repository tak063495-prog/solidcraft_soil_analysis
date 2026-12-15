"""Analytic history, clipping, turning direction and certification tests."""

import math
import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from chain_balance import (
    ATTO,
    INPUT,
    LIMIT,
    TRANSFER,
    describe,
    digest,
    load,
    output,
    overlap,
)
from chain_bounds import history_ratio, invariant, up
from normal_rational import POWERS
from slip_chain import build, gain, integrate


def constant(x, y, p):
    a = np.empty((2, 3, 15), object)
    a[:] = np.array([x, y, p], object)[None, :, None]
    return a


class SlipChain(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.exe, cls.code = build(Path(folder.name))

    def test_history(self):
        h = 75 << 40
        zero = constant(0, 0, 2 * h)
        slip = constant(5 * h, 0, 2 * h)
        turn = constant(-h, 4 * h, 2 * h)
        turn[1, 1] *= -1
        for depth in (0, 2):
            rows = integrate(self.exe, [zero, slip, zero, turn], depth, depth + 2)
            for (_, error, m), sign in zip(rows, [1, -1], strict=True):
                exact = np.array([4 * h // 75, sign * 8 * h // 75], object)
                self.assertLessEqual(abs(m - exact[:, None]).sum(), error)
                self.assertLess(error, 1000)

    def test_clipped_then_stuck(self):
        h = 1 << 42
        a = constant(0, 0, 3 * h)
        a[:, 0] = [4 * h + i * h // 2 for i, _, _ in POWERS]
        # The second step keeps the old slip, (2 lambda - 1/2)+.
        # Its mean against 2(1-lambda) is 9/32.
        rows = integrate(self.exe, [a, constant(0, 0, 2 * h)], 1, 6)
        for _, error, m in rows:
            self.assertLessEqual(abs(m[0].sum() - 9 * h // 32) + abs(m[1]).sum(), error)
            self.assertLess(error, 1000)

    def test_curved_direction(self):
        h = 12 << 39
        a = constant(0, 0, 1)
        # z = 12 h (1-lambda^2, 2 lambda), norm = 12 h (1+lambda^2).
        # R = (12-3 lambda) h (1+lambda^2), s = 3 h lambda (1-lambda^2,2 lambda).
        for k, (i, _, _) in enumerate(POWERS):
            u, v, w = [h * math.comb(i, j) // math.comb(4, j) for j in range(1, 4)]
            a[:, :, k] = [12 * (h - v), 24 * u, 2 * (4 * h - u + 4 * v - w)]
        last = None
        for depth in (2, 4, 6):
            _, error, m = integrate(self.exe, [a], depth, depth)[0]
            diff = 0
            for k, (i, _, _) in enumerate(POWERS):
                # Normalized Bernstein test gives a Beta(i+1,6-i) law.
                u, v, w = [
                    Fraction(h * math.comb(i + j, j), 15 * math.comb(6 + j, j))
                    for j in range(1, 4)
                ]
                diff += abs(m[0, k] - 3 * (u - w)) + abs(m[1, k] - 6 * v)
            self.assertLessEqual(diff, error)
            if last is not None:
                self.assertLess(error, last)
            last = error

    def test_invalid(self):
        good = constant(0, 0, 1)
        for bad in (
            [],
            [good] * 33,
            [constant(0, 0, -1)],
            [constant(1 << 61, 0, 1)],
            [good.astype(float)],
        ):
            with self.assertRaises(ValueError):
                integrate(self.exe, bad, 1, 2)
        with self.assertRaises(ValueError):
            integrate(self.exe, [good], 2, 1)
        self.assertTrue(1 < gain(4) < gain(0))

    def test_weighted_box(self):
        class Half:
            @staticmethod
            def apply(f):
                return up(f, 2)

        base = np.arange(600).astype(object)
        e, forces, factor, count = invariant(base, Half(), lambda e: e)
        self.assertEqual(factor, 500000000)
        self.assertGreater(count, 1)
        np.testing.assert_array_equal(e, 2 * (base + 1))
        np.testing.assert_array_equal(forces, e)
        with self.assertRaises(ValueError):
            invariant(base, Half(), lambda e: 2 * e)

    def test_strict_history_gate(self):
        zero = np.zeros(25, object)
        f = zero.copy()
        f[0] = 10**8
        args = (np.array([0], object), 1, Fraction(0), Fraction(2))
        self.assertEqual(describe(args, zero)["status"], "below")
        self.assertEqual(history_ratio(f, Fraction(2)), ATTO * LIMIT)
        self.assertEqual(describe(args, f)["status"], "unresolved")
        with self.assertRaises(ValueError):
            history_ratio(-f, Fraction(2))
        with self.assertRaises(ValueError):
            overlap(describe(args, f), {"center_floor": 100, "radius_upper": 2})

    def test_continuation(self):
        for step in (832, 833, 834):
            current = load(output(step))
            previous = load(output(step - 1))
            self.assertEqual(current["prior"], digest(output(step - 1)))
            self.assertEqual(current["step"], step)
            self.assertEqual(current["source"], self.code)
            for side in ("plus", "minus"):
                old = previous["sides"][side]
                r = current["sides"][side]
                self.assertGreater(r["possible_cells"], old["possible_cells"])
                self.assertEqual(r["record"], old["record"])
                self.assertTrue(
                    all(
                        x >= y >= 0
                        for x, y in zip(r["outgoing"], old["outgoing"], strict=True)
                    )
                )
                self.assertGreater(
                    r["after"]["history_upper"], old["after"]["history_upper"]
                )
                self.assertLess(r["after"]["upper"], ATTO * LIMIT)
                self.assertGreater(r["saved"]["lower"], ATTO * LIMIT)
                self.assertGreater(r["before"]["lower"], ATTO * LIMIT)
                self.assertEqual(len(r["correction"]), 600)
                self.assertLess(r["factor_ppb"], 10**9)
                self.assertLess(r["change_upper"] + r["corrected_error_upper"], 10**9)
                overlap(r["coarse"], r["after"])

    def test_next_history_budget(self):
        from chain_balance import geometry, integers

        f, q = integers(geometry().load)
        scale = Fraction(f @ f, q * q)
        for side, upper in (("plus", 136300838), ("minus", 136300958)):
            carry = load(output(834))["sides"][side]["outgoing"]
            self.assertEqual(history_ratio(np.array(carry, object), scale), upper)
            self.assertGreater(upper, ATTO * LIMIT)

    def test_831(self):
        self.assertEqual(digest(TRANSFER), INPUT)
        data = load(output(831))
        self.assertEqual(data["source"], self.code)
        self.assertEqual(data["prior"], INPUT)
        self.assertEqual(data["step"], 831)
        for side in ("plus", "minus"):
            r = data["sides"][side]
            previous = load(TRANSFER)["sides"][side]
            self.assertEqual(previous["record"], r["record"])
            self.assertEqual(r["possible_cells"], 868)
            self.assertEqual(r["saved"]["history_upper"], 0)
            for name in ("saved", "before"):
                self.assertGreater(r[name]["lower"], ATTO * LIMIT)
                self.assertEqual(r[name]["status"], "exceeds")
            self.assertEqual(r["after"]["history_upper"], previous["ratio_1e-18"])
            self.assertLess(r["after"]["upper"], ATTO * LIMIT)
            self.assertEqual(r["after"]["status"], "below")
            self.assertEqual(len(r["correction"]), 600)
            self.assertEqual(len(r["outgoing"]), 25)
            self.assertLess(r["factor_ppb"], 10**9)
            self.assertLess(r["corrected_error_upper"], r["change_upper"])
            overlap(r["coarse"], r["after"])
