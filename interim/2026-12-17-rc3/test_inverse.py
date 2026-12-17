"""Check cancellation, uncertainty and exact integer inclusion independently."""

import json
import unittest

import numpy as np
import paired_inverse as inv

S = inv.SCALE


class Enclosure(unittest.TestCase):
    def test_scalar_block_and_uncertainty(self):
        eye = np.eye(2, dtype=int).astype(object)
        c = eye * (S // 2)
        e = np.array([[S // 4]], object)
        op, left = inv.compare(c, e, eye * (2 * S))
        self.assertEqual(op[0, 0], S // 2)
        self.assertEqual(left[0, 0], 2 * S)
        rate, x = inv.enclosure(c, e, np.array([73], object))
        self.assertEqual(rate, 500000000)
        # Integer ceiling iteration can stop one unit above the least box.
        self.assertGreaterEqual(2 * x[0], 292 + x[0])
        self.assertLessEqual(x[0], 293)

    def test_rotated_blocks_and_both_signs(self):
        # A skew-symmetric feedback with norm 2. Direct norm iteration
        # diverges. The exact solution has length sqrt(5) for load 5.
        c = np.array([[0, -2 * S], [2 * S, 0]], object)
        e = np.zeros((1, 1), object)
        rate, x = inv.enclosure(c, e, np.array([5], object))
        self.assertLessEqual(rate, 1)
        self.assertEqual(x.tolist(), [3])
        self.assertEqual(inv.enclosure(-c, e, np.array([5], object))[1].tolist(), [3])

    def test_singular_or_unguaranteed(self):
        c = np.zeros((2, 2), object)
        e = np.array([[S]], object)
        with self.assertRaisesRegex(ValueError, "contraction"):
            inv.enclosure(c, e, np.array([1], object))
        e[0, 0] = 0
        op, _ = inv.compare(c, e, c)
        self.assertEqual(op[0, 0], S)
        with self.assertRaises(ValueError):
            inv.enclosure(
                c, -np.ones((1, 1), dtype=int).astype(object), np.array([1], object)
            )
        with self.assertRaises(ValueError):
            inv.compare(c.astype(float), e, c)
        with self.assertRaises(ValueError):
            inv.enclosure(c, e, np.array([-1], object))

    def test_archive(self):
        rows = inv.report()
        self.assertEqual(rows, json.loads((inv.HERE / "inverse.json").read_bytes()))
        old = json.loads((inv.ARCHIVE / "products.json").read_bytes())
        for name, item in rows.items():
            self.assertLess(item["preconditioned_ppb"], inv.PPB)
            self.assertLess(item["preconditioned_ppb"], item["direct_ppb"])
            if name.startswith("890-"):
                self.assertGreaterEqual(item["direct_ppb"], inv.PPB)
                self.assertLess(item["unit_response_milli"], 49000)
                self.assertLess(
                    item["unit_response_milli"] * 6,
                    old[name]["unit_response_milli"][-1][1],
                )
