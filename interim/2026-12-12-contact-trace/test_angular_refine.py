"""Independent checks of angular carry and unchanged corrected histories."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import test_slip_chain as analytic
from angular_refine import (
    END,
    OUT,
    PIN,
    build,
    digest,
    integrate,
    load,
    output,
    overlap,
)
from normal_rational import POWERS


class Angular(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.exe, cls.code = build(Path(folder.name), angular=True)
        other = TemporaryDirectory()
        cls.addClassCleanup(other.cleanup)
        cls.base, _ = build(Path(other.name), angular=False)

    test_history = analytic.SlipChain.test_history
    test_clipped_then_stuck = analytic.SlipChain.test_clipped_then_stuck
    test_curved_direction = analytic.SlipChain.test_curved_direction

    def test_turn_after_mixed_cell(self):
        h = 1 << 40
        c = analytic.constant(0, 0, 3 * h)
        c[:, 0] = [4 * h + i * h // 2 for i, _, _ in POWERS]
        # First activation cuts the face. Both an advancing, rotating
        # tangential step and a reversing step are checked separately.
        for x, y, p in [(h // 5, h // 10, 2 * h), (-3 * h, -h, 2 * h)]:
            a = c.copy()
            a[:, 0] += x
            a[:, 1] += y
            a[:, 2] = p
            path = [c, a]
            newer = integrate(self.exe, path, 3, 6)
            prior = integrate(self.base, path, 6, 8)
            for (_, e, m), (_, f, n) in zip(newer, prior, strict=True):
                # The Euclidean error of every component is bounded
                # by the sum of the two independent enclosures.
                self.assertLessEqual(max(abs(m - n).flat), e + f)

    def test_perturbed_quartic_histories(self):
        rng = np.random.default_rng(836)
        h = 1 << 40
        for _ in range(8):
            path = []
            for j in range(4):
                a = analytic.constant((4 + j) * h, 2 * h, 3 * h)
                a += rng.integers(-h // 8, h // 8, size=a.shape).astype(object)
                path.append(a)
            left = integrate(self.exe, path, 3, 5)
            right = integrate(self.base, path, 5, 7)
            for (_, e, m), (_, f, n) in zip(left, right, strict=True):
                delta = m - n
                self.assertLessEqual((delta**2).sum(), (e + f) ** 2)

    def test_first_new_step(self):
        from direction_balance import ANGULAR, DIRECTION

        data = load(output(837))
        self.assertEqual(data["source"], self.code)
        self.assertEqual(data["prior"], PIN)
        self.assertEqual(data["angular"], ANGULAR)
        self.assertEqual(ANGULAR, digest(OUT))
        self.assertEqual(data["direction"], DIRECTION)
        for side, r in data["sides"].items():
            old = load(output(END))["sides"][side]
            self.assertEqual(len(r["correction"]), 600)
            self.assertEqual(r["record"], old["record"])
            self.assertEqual(r["second"]["depth"], 11)
            self.assertGreater(r["saved"]["lower"], 10**8)
            self.assertGreater(r["before"]["lower"], 10**8)
            self.assertLess(r["after"]["upper"], 10**8)
            self.assertLess(r["factor_ppb"], 10**9)
            self.assertLessEqual(r["after"]["history_upper"], 5641434)
            self.assertTrue(
                all(a >= b for a, b in zip(r["outgoing"], old["outgoing"], strict=True))
            )
            overlap(r["coarse"], r["after"])

    def test_certified_endpoint(self):
        self.assertEqual(digest(output(END)), PIN)
        data = load(OUT)
        self.assertEqual(data["source"], self.code)
        self.assertEqual(data["reference"], PIN)
        for side, (first, last) in data["sides"].items():
            old = load(output(END))["sides"][side]["after"]
            self.assertEqual(first["status"], "unresolved")
            self.assertEqual(last["status"], "below")
            self.assertLess(last["upper"], 10**8)
            self.assertEqual(old["history_upper"], last["history_upper"])
            self.assertLess(last["radius_upper"], old["radius_upper"])
            self.assertLess(last["visits"], old["visits"])
            overlap(first, last)
            overlap(last, old)
