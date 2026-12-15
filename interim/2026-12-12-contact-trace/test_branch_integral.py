"""Require bit-identical bounds, traversal counts, and all vector moments."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import integrate
from slip_chain import build
from slip_chain import integrate as serial


class Branches(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        cls.folder = Path(work.name)
        cls.exe, _ = build(cls.folder, angular=True)

    def test_same_tree(self):
        rng = np.random.default_rng(841)
        for size in (1, 5, 12):
            history = []
            for i in range(size):
                c = np.full((2, 3, 15), 3 * 10**12, dtype=object)
                c[:, 0] = (
                    np.array([2 * 10**12, 4 * 10**12], object)[:, None] + i * 10**11
                )
                c[:, 1] = rng.integers(-2 * 10**12, 2 * 10**12, size=(2, 15)).astype(
                    object
                )
                history.append(c)
            ref = serial(self.exe, history, 3, 6)
            for depth in (0, 1, 3):
                result = integrate(self.exe, history, 3, 6, depth=depth, workers=2)
                for a, b in zip(result, ref, strict=True):
                    self.assertEqual(a[:2], b[:2])
                    np.testing.assert_array_equal(a[2], b[2])

    def test_stop_and_dimensions(self):
        h = [np.full((2, 3, 15), 1, object)]
        h[0][:, 0] = 100
        with self.assertRaises(InterruptedError):
            integrate(self.exe, h, 4, 5, stop=self.folder)
        for options in ({"depth": 5}, {"workers": 0}, {"workers": 9}):
            with self.assertRaises(ValueError):
                integrate(self.exe, h, 4, 5, **options)
