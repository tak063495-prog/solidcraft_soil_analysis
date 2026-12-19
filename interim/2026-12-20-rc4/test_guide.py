"""Test checkpoint safety independently of sparse factorization behavior."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "2026-12-17-rc3"))
import bisect_path


class SmallModel:
    coords = cells = free = load = ids = w = np.ones(1)
    iterations = 0

    def newton(self, seed, s, t, f, alphas, limit):
        self.iterations += 1
        if abs(seed[0]) > 1 / 64:
            return None
        return seed, None, 1

    def evaluate(self, v, s, t, f, flag):
        return 0, None, s, None, 1, 1

    def prefix(self, path, count, f):
        with np.load(path) as data:
            rows = data["progress"][:count].tolist()
            hist = list(data["u"][:count])
        return rows, hist, hist[-1], np.zeros((1, 4))


class Guide(unittest.TestCase):
    def test_prefix_exit_and_restart(self):
        with (
            tempfile.TemporaryDirectory() as d,
            patch.object(bisect_path, "Crossing", return_value=SmallModel()),
            patch("builtins.print"),
        ):
            base = Path(d)
            source, partial, dest = [
                base / (n + ".npz") for n in ("source", "partial", "dest")
            ]
            mesh = {
                k: getattr(SmallModel, k)
                for k in ("coords", "cells", "free", "ids", "load")
            }
            grid = np.arange(1, 17).reshape(-1, 1) / 16
            np.savez(source, **mesh, progress=grid[:3], u=grid[:3], factor=1.34)
            with self.assertRaises(ValueError):
                bisect_path.solve(source, partial, "local", 400)
            with self.assertRaisesRegex(SystemExit, "incomplete"):
                bisect_path.solve(
                    source, partial, "local", 400, partial_guide=True, subdivide=4
                )
            with np.load(partial) as a:
                self.assertEqual(a["progress"][-1, 0], 3 / 16)
                self.assertEqual(a["progress"][0, 0], 1 / 128)
            np.savez(source, **mesh, progress=grid, u=grid, factor=1.34)
            with self.assertRaises(ValueError):
                bisect_path.solve(source, dest, "local", 400, resume=partial, keep=999)
            with self.assertRaises(ValueError):
                bisect_path.solve(
                    source, dest, "local", 400, resume=partial, factor=1.33
                )
            with self.assertRaises(ValueError):
                bisect_path.solve(source, dest, "local", 400, resume=partial, minimum=0)
            bisect_path.solve(
                source, dest, "local", 400, resume=partial, keep=4, minimum=1048576
            )
            with np.load(dest) as a:
                self.assertEqual(a["progress"][-1, 0], 1)
                self.assertTrue(set(np.arange(1, 33) / 32) <= set(a["progress"][:, 0]))
