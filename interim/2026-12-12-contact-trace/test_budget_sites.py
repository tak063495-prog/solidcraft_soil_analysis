import csv
import hashlib
import io
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np
from budget_rule import positive_rule
from budget_sites import ALPHA, batches, nodal, slips, transfer, write_csv
from budget_tree import blocks
from slip_area import RATIO


class ExportTest(unittest.TestCase):
    def setUp(self):
        w, coords, self.bern = positive_rule()
        self.data = {
            "weights": w.tolist(),
            "barycentric": coords.tolist(),
            "mesh": {"points": 30, "skipped_m2": 0.0},
        }
        self.codes = np.array([8, 9, 10, 11, 3])
        self.leaves = self.codes, np.zeros(5, dtype=bool)

    def test_parent_basis_independent_of_subdivision(self):
        np.testing.assert_array_equal(nodal(ALPHA / 4), np.eye(15))
        codes = np.array([4**13 * 2 + 482768, 11, 3, 13, 14, 61, 251, 1023])
        leaves = codes, np.zeros(len(codes), dtype=bool)
        for (idx, face, block, area), (j, ids, _, bary, xy, w) in zip(
            blocks(codes), batches(*leaves, self.data), strict=True
        ):
            self.assertEqual(face, j)
            np.testing.assert_array_equal(ids, codes[idx])
            np.testing.assert_allclose(w.reshape(-1, 6).sum(axis=1), area, rtol=1e-15)
            np.testing.assert_allclose(
                nodal(bary), (self.bern @ block).reshape(-1, 15), rtol=0, atol=6e-15
            )
            self.assertTrue(np.all((xy[:, 0] > xy[:, 1]) == bool(face)))

    def test_export_and_check(self):
        out = io.BytesIO()
        report = transfer(out, False, self.data, self.leaves)
        self.assertEqual(report["sha256"], hashlib.sha256(out.getvalue()).hexdigest())
        rows = list(csv.DictReader(io.StringIO(out.getvalue().decode())))
        self.assertEqual(len(rows), 30)
        for p in range(5):
            for q in range(5 - p):
                actual = math.fsum(
                    float(r["x_m"]) ** p
                    * float(r["y_m"]) ** q
                    * float(r["area_weight_m2"])
                    for r in rows
                )
                self.assertAlmostEqual(actual, 1 / (p + 1) / (q + 1), delta=1e-15)
        out.seek(0)
        self.assertEqual(transfer(out, True, self.data, self.leaves), report)
        for bad in (out.getvalue()[:-5], out.getvalue() + b"\n", b"unrelated"):
            with self.assertRaises(ValueError):
                transfer(io.BytesIO(bad), True, self.data, self.leaves)

    def test_fixed_slip_sign_reversal_and_skipped_area(self):
        self.data["mesh"] = {"points": 24, "skipped_m2": 0.5}
        self.data["series"] = {
            "minus": {
                "rows": [
                    {
                        "step": i,
                        "inside_continuous_prefix": i < 3,
                        "six_m3": [v * 1e-6, 0],
                    }
                    for i, v in enumerate([0, 1, 1, -1])
                ]
            }
        }
        jumps = np.zeros((4, 2, 15, 3))
        jumps[..., 2] = -1 / RATIO
        jumps[:, :, :, 0] = np.array([0, 3, 2.5, -3])[:, None, None]
        jumps *= 1e-6
        empty = self.leaves[1].copy()
        empty[-1] = True
        out = io.BytesIO()
        report = transfer(
            out, False, self.data, (self.codes, empty), ("minus", 3, jumps)
        )
        self.assertEqual(report["area_m2"], 0.5)
        rows = list(csv.DictReader(io.StringIO(out.getvalue().decode())))
        self.assertEqual(
            {
                (r["face"], r["side"], r["step"], r["inside_continuous_prefix"])
                for r in rows
            },
            {("0", "minus", "3", "0")},
        )
        np.testing.assert_allclose([float(r["slip_x_m"]) for r in rows], -2e-6)
        with self.assertRaises(AssertionError):
            next(slips(np.eye(15), np.zeros((1, 15, 3))))

    def test_file_safety(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "export.csv"
            p.write_bytes(b"existing")
            with self.assertRaises(FileExistsError):
                write_csv(p)
            with self.assertRaises(ValueError):
                write_csv(p, check=True)
            self.assertEqual(p.read_bytes(), b"existing")
            target = p.with_name("second.csv")
            for side, step in (
                ("plus", 829),
                ("minus", 851),
                (None, 830),
                ("plus", None),
            ):
                with self.assertRaises(ValueError):
                    write_csv(target, side=side, step=step)
            target.with_suffix(".stop").touch()
            with self.assertRaises(RuntimeError):
                write_csv(target)
            self.assertFalse(target.exists())


if __name__ == "__main__":
    unittest.main()
