import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from duffy_pair import build, distance
from tangent_path import binary, fields


class DuffyPairTests(unittest.TestCase):
    def test_zero_reference_and_selection(self):
        delta = np.array([1.0, 4.0, 9.0])
        sq = np.array([0.0, 1.0, 0.0])
        self.assertIsNone(distance(delta, sq, [0, 2])["relative"])
        self.assertEqual(distance(delta, sq, [1])["relative"], 2.0)

    @unittest.skipUnless(shutil.which("rustc"), "requires rustc")
    def test_opposite_slips_do_not_cancel_in_difference(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d) / "run"
            exe = build(folder, False)
            self.assertEqual(build(folder, True), exe)
            grid = np.zeros((2, 26))
            grid[:, 0] = 0.5
            grid[0, 1] = grid[1, 2] = 1
            a = np.zeros((3, 25, 3))
            a[:, :2, 2] = -1e-5
            b = a.copy()
            a[1:, 0, 0] = 2e-5
            a[1:, 1, 0] = -2e-5
            b[1:, :, 0] = -a[1:, :, 0]
            for key, values in (("grid", grid), ("left", a), ("right", b)):
                binary(folder / key, values, False)
            command = [
                exe,
                folder / "left",
                folder / "right",
                folder / "grid",
                folder,
                folder / "stop",
            ]
            subprocess.run(command, check=True)
            delta = np.fromfile(folder / "difference.bin", dtype="<f8")
            np.testing.assert_allclose(delta, [0, 1e-10, 1e-10], rtol=1e-14, atol=0)
            for name in ("left", "right"):
                _, mean, sq, _ = fields(folder / f"{name}.bin", 2, 3)
                np.testing.assert_array_equal(mean, 0.0)
                np.testing.assert_allclose(sq * 4, delta, rtol=1e-14, atol=0)
            self.assertAlmostEqual(distance(delta, sq, [0, 1, 2])["relative"], 2.0)
            (folder / "paired.rs").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "different pair"):
                build(folder, True)
