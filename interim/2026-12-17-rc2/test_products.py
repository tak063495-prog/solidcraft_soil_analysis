import contextlib
import io
import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from products import SCALE, bound, initial, norm, quantize, split, square, unit_response


class Products(unittest.TestCase):
    def test_replay_saved_blocks(self):
        from products import run

        with contextlib.redirect_stdout(io.StringIO()):
            records = run()
        self.assertEqual(records, json.loads((HERE / "products.json").read_bytes()))
        for side in ("plus", "minus"):
            result = records["890-" + side]
            self.assertGreater(result["old_ppb"], 10**9)
            self.assertLess(dict(result["products_ppb"])[4], 10**9)
            self.assertLessEqual(dict(result["unit_response_milli"])[16], 300432)

    def test_response_requires_a_positive_margin(self):
        load = np.full(2, SCALE, object)
        a = np.array([[SCALE // 2, SCALE // 4], [0, SCALE // 2]], object)
        x = unit_response(a, load)
        self.assertTrue(np.all(x >= np.array([3 * SCALE, 2 * SCALE], object)))
        self.assertLess(max(x), 3 * SCALE + 100)
        self.assertIsNone(unit_response(a * 2, load))

    def test_exact_and_rounded_norm(self):
        self.assertEqual(norm(np.eye(2, dtype=object) * 5), 5)
        self.assertEqual(norm(np.array([[3, -4], [4, 3]])), 5)
        self.assertEqual(norm(np.array([[1, 1], [0, 0]])), 2)
        self.assertEqual(norm(np.zeros((2, 2), int)), 0)
        self.assertEqual(norm(np.array([[-3, 0], [0, 4]], object) * 10**45), 4 * 10**45)

    def test_cancellation_requires_signed_product(self):
        c = np.array([[1, 1], [-1, -1]], object)
        center = np.kron(c, np.array([[1, 0], [0, 1]], object)) * SCALE
        err = np.zeros((2, 2), object)
        self.assertEqual(bound(center, err), 2 * 10**9)
        self.assertEqual(bound(*square(center, err)), 0)

    def test_independent_factors_are_enclosed(self):
        rng = np.random.default_rng(1901)
        for _ in range(16):
            c = rng.integers(-7, 8, size=(6, 6)).astype(object)
            noise = rng.integers(-3, 4, size=(2, 6, 6)).astype(object)
            # Every 2x2 noise block has Frobenius norm at most six.
            e = np.full((3, 3), 6, object)
            x, y = quantize(c * SCALE, e * SCALE, 19)
            z, w = square(x, y)
            diff = (c + noise[0]) @ (c + noise[1]) * SCALE - z * 19**2
            for i, row in enumerate(split(diff)):
                for j, block in enumerate(row):
                    self.assertLessEqual(norm(block), w[i, j] * 19**2)

    def test_stored_component_order_and_units(self):
        m = np.zeros((25, 25, 2, 2), object)
        m[7, 3, 1, 0] = -2
        p = {
            "center": m.reshape(25, 100).tolist(),
            "radius": np.zeros((25, 25), object).tolist(),
            "den": 5,
            "k": 3,
            "unit": 2,
        }
        c, e = initial(p)
        self.assertEqual(c[14, 7], -3 * SCALE // 10)
        self.assertEqual(np.count_nonzero(c), 1)
        self.assertFalse(e.any())
        p["radius"][5][4] = -1
        with self.assertRaises(ValueError):
            initial(p)
