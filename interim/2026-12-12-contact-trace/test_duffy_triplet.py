import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from duffy_pair import build as build_pair
from duffy_triplet import binary, build, checked, compare, fields


class DuffyTripletTests(unittest.TestCase):
    def test_no_change_has_no_order(self):
        empty = compare(np.zeros((2, 7)), np.zeros(2), np.arange(2))
        self.assertIsNone(empty["cosine"])
        self.assertIsNone(empty["log2_ratio"])
        self.assertIsNone(empty["peak_sampled_56_m"]["point"])
        self.assertIsNone(empty["slip_56"]["relative"])

    def test_no_silent_cancellation(self):
        values = np.array([[1, 1, 1, 4, 1, 1, 0], [4, 1, -2, 1, 1, 0, 1]], float)
        result = compare(values, np.array([2, 0]), np.arange(2))
        self.assertAlmostEqual(result["cosine"], -1 / np.sqrt(10))
        self.assertAlmostEqual(result["log2_ratio"], np.log2(np.sqrt(2.5)))
        self.assertEqual(result["peak_opposed_fraction"], {"step": 2, "value": 1})
        self.assertAlmostEqual(result["slip_56"]["relative"], 1.0)
        self.assertEqual(compare(values, np.ones(2), np.array([1]))["cosine"], -1)

    def test_impossible_moments(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "stats.bin"

            def validate():
                return checked(
                    path, 2, np.array([1.0]), np.zeros((1, 2)), np.ones((2, 1))
                )

            data = np.array([1, 1, -1, 0, 1, 0, 1], dtype="<f8")
            data.tofile(path)
            np.testing.assert_array_equal(validate()[0], data)
            for k, bad in [
                (1, -1),
                (2, -1.1),
                (3, 0.5),
                (4, 0.9),
                (5, 2),
                (5, 0.5),
                (6, 1.1),
                (6, -1),
            ]:
                v = data.copy()
                v[k] = bad
                v.tofile(path)
                with self.assertRaisesRegex(ValueError, "inconsistent"):
                    validate()
            data[:-1].tofile(path)
            with self.assertRaisesRegex(ValueError, "invalid"):
                validate()

    @unittest.skipUnless(shutil.which("rustc"), "requires rustc")
    def test_pointwise_difference_reproduces_pair_through_opening(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            old = root / "old"
            new = root / "new"
            pair = build_pair(old, False)
            triplet = build(new, False)
            self.assertEqual(triplet, build(new, True))
            pts = 128
            grid = np.zeros((pts, 26))
            grid[:, 0] = 1 / pts
            grid[:, 1] = 1
            grid[-1, 1:3] = [0, 1]
            binary(root / "grid", grid, False)
            for level, magnitude in zip("456", (4e-5, 2e-5, 3e-5), strict=True):
                u = np.zeros((4, 25, 3))
                u[:, :, 2] = -1e-5
                u[1:, 0, 0] = magnitude
                u[1:, 1, 0] = -2 * magnitude
                u[2, :, 2] = 1e-5
                binary(root / level, u, False)
            cmd = [
                triplet,
                root / "4",
                root / "5",
                root / "6",
                root / "grid",
                new,
                root / "stop",
            ]
            (root / "stop").touch()
            stopped = subprocess.run(cmd, capture_output=True, check=False)
            self.assertNotEqual(stopped.returncode, 0)
            self.assertFalse((new / "stats.bin").exists())
            (root / "stop").unlink()
            subprocess.run(
                [pair, root / "4", root / "5", root / "grid", old, root / "stop"],
                check=True,
            )
            subprocess.run(cmd, check=True)
            _, a, sa, _ = fields(old / "right.bin", pts, 4)
            _, b, sb, _ = fields(new / "forces.bin", pts, 4)
            diff = np.fromfile(old / "difference.bin", dtype="<f8")
            rows = checked(new / "stats.bin", pts, diff, a - b, (sa, sb))
            result = compare(rows, sb, np.arange(4))
            self.assertAlmostEqual(result["cosine"], -1)
            self.assertAlmostEqual(result["log2_ratio"], 1)
            self.assertEqual(result["peak_opposed_fraction"]["value"], 1.0)
            self.assertEqual(result["peak_sampled_56_m"]["point"], 127)
            self.assertAlmostEqual(result["peak_sampled_56_m"]["value"], 2e-5)
            np.testing.assert_allclose(rows[2:, 1], rows[1, 1], rtol=1e-13, atol=0)
            # Opening releases the elastic part into slip. Reclosure with no
            # horizontal motion must preserve that new, nonzero value.
            self.assertAlmostEqual(a[1, 0], (127 * 5e-6 - 25e-6) / 128)
            np.testing.assert_allclose(a[2:, 0], 125 * 2e-5 / 128, rtol=1e-13, atol=0)
            np.testing.assert_array_equal(a[2], a[3])
