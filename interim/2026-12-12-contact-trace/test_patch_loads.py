"""Project the split tree's moment errors onto the actual 25 paired nodes."""

import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import combine, integrate, load_radius, partition
from chain_balance import solve
from first_slip import UNIT, dual
from slip_chain import build, gain
from slip_chain import integrate as serial

IDS = np.array([[0, 18, 17, 16, 15, 5, 21, 20, 19, 9, 23, 22, 12, 24, 14], range(15)])


class TestPatchLoads(unittest.TestCase):
    def test_invalid_depths(self):
        for levels in ((11,), (10, 11), (13, 12), (11, 14), (11, 12.0)):
            with self.assertRaisesRegex(ValueError, "correction depths"):
                solve(*([None] * 7), (10, 11, 13), corrections=2, update_depths=levels)
        for opt in ({"resume_fine": True}, {"final_update_depth": 12}):
            with self.assertRaisesRegex(ValueError, "correction depths"):
                solve(
                    *([None] * 7),
                    (10, 11, 13),
                    corrections=2,
                    update_depths=(12, 13),
                    **opt,
                )

    def test_moment_errors(self):
        rng = np.random.default_rng(847)
        for depth in (0, 1, 2, 3):
            leaves = []
            roots = [
                partition(
                    [np.full((3, 15), k, object) * np.array([[5], [2], [1]], object)],
                    depth,
                    leaves,
                )
                for k in (1, 2)
            ]
            self.assertEqual(len(leaves), 2 * 4**depth)
            for _ in range(3):
                ans = []
                for _leaf in leaves:
                    # Exact 3-4-5 perturbation at a random local coefficient.
                    # Keep odd factors so the transpose floors negative values.
                    magnitude = int(rng.integers(10**8, 10**10))
                    v = np.zeros((2, 15), object)
                    v[:, int(rng.integers(15))] = [3 * magnitude, -4 * magnitude]
                    ans.append((1, 5 * magnitude, v))
                rows = [combine(r, ans) for r in roots]
                bound = load_radius(roots, ans, rows, depth, IDS)
                center, den, _ = dual(rows, IDS)
                actual = Fraction(2 * sum((center**2).flat), den**2)
                self.assertGreaterEqual(bound**2, actual)
                previous, tighter = load_radius(roots, ans, rows, depth, IDS, gram=True)
                self.assertEqual(previous, bound)
                self.assertLessEqual(tighter, bound)
                self.assertGreaterEqual(tighter**2, actual)

    def test_split_localization(self):
        # The two faces project onto shared nodes. The triangle inequality
        # must be applied before squaring the paired force norm.
        depth = 3
        v = np.full((3, 15), 1, object)
        v[0] = 5
        leaves = []
        roots = [partition([v], depth, leaves) for _ in range(2)]
        size = len(leaves)
        e = 10**18
        answers = [(1, e, np.zeros((2, 15), object)) for _ in leaves]
        rows = [combine(r, answers) for r in roots]
        bound = load_radius(roots, answers, rows, depth, IDS)
        previous, tighter = load_radius(roots, answers, rows, depth, IDS, gram=True)
        self.assertEqual(previous, bound)
        self.assertLess(tighter, previous)
        self.assertEqual(
            tighter,
            Fraction(47951494111445778465266421875, 348170636049013202315378688),
        )
        prior = gain(4) * sum(r[1] for r in rows) * 200000 / (2 * UNIT)
        self.assertLess(bound, prior)
        self.assertEqual(
            bound, Fraction(24782771915631720793701203125, 116056878683004400771792896)
        )
        self.assertGreater(bound, 0)
        for invalid in ([None, None], [roots[0], roots[0]]):
            with self.assertRaises(ValueError):
                load_radius(invalid, answers, rows, depth, IDS)
        with self.assertRaises(ValueError):
            load_radius(roots, answers, [(1, 0, None)] * 2, depth, IDS)
        with self.assertRaises(ValueError):
            load_radius(roots, answers, rows, depth, IDS[:, :10])
        with self.assertRaises(ValueError):
            load_radius(roots, answers[: size - 1], rows, depth, IDS)

    def test_sticking_input_rounding(self):
        rows = [(1, 3, None)] * 2
        self.assertGreater(load_radius([None, None], [], rows, 4, IDS), 0)
        self.assertEqual(load_radius([None, None], [], [(1, 0, None)] * 2, 4, IDS), 0)

    def test_parallel_reconstruction(self):
        fields = []
        for j in range(4):
            m = np.full((2, 3, 15), 10**12, object)
            m[:, 0] = np.array([10**11, 11 * 10**11], object)[:, None] + j * 10**11
            m[:, 1] = np.arange(15).astype(object) * 10**10
            fields.append(m)
        with TemporaryDirectory() as tmp:
            exe, _ = build(Path(tmp), angular=True)
            ref = serial(exe, fields, 4, 6)
            results = []
            for workers in (1, 3):
                rows, bound = integrate(
                    exe, fields, 4, 6, workers=workers, indices=IDS, depth=3
                )
                self.assertIsInstance(bound, Fraction)
                projected, (old, improved) = integrate(
                    exe, fields, 4, 6, workers=workers, indices=IDS, depth=3, gram=True
                )
                self.assertEqual(bound, old)
                self.assertTrue(0 < improved <= old)
                results.append((bound, improved))
                for answer in (rows, projected):
                    for a, b in zip(answer, ref, strict=True):
                        self.assertEqual(a[:2], b[:2])
                        np.testing.assert_array_equal(a[2], b[2])
            self.assertEqual(*results)
