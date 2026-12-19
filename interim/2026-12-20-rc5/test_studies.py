"""Geometric, provenance and restart invariants used in the added studies."""

import json
import unittest
from pathlib import Path

import numpy as np
from benchmarks import PREVIOUS, response
from load_predictor import sample
from local_slip import grouped, sp, triangles

HERE = Path(__file__).resolve().parent


class Studies(unittest.TestCase):
    def test_triangle_order_and_area(self):
        data = json.loads((HERE / "sectors.json").read_bytes())
        _, head = sp.chain_to(864)
        for row in data.values():
            self.assertEqual(row["source"]["chain"], head)
        cells = triangles()
        self.assertEqual(cells.shape, (2048, 3, 2))
        self.assertTrue((cells[:1024, :, 0] <= cells[:1024, :, 1]).all())
        self.assertTrue((cells[1024:, :, 0] >= cells[1024:, :, 1]).all())
        a, b, c = cells.transpose(1, 0, 2)
        x, y = (b - a).T
        u, v = (c - a).T
        np.testing.assert_array_equal(abs(x * v - y * u), np.full(2048, 1 / 1024))

    def test_integer_sum_exceeds_machine_word(self):
        m = (1 << 30) - 1
        self.assertEqual(grouped(np.full((32, 2), m, np.int64), 16), [32 * m * m] * 2)
        with self.assertRaises(ValueError):
            grouped(np.full((32, 2), m + 1, np.int64), 16)

    def test_guide_interpolation(self):
        q = np.array([0, 0.25, 1])
        u = np.array([[0.0, 0.0], [3.0, -2.0], [9.0, 7.0]])
        for i, t in enumerate(q):
            np.testing.assert_array_equal(sample(q, u, t), u[i])
        np.testing.assert_allclose(
            sample(q, u, 0.5), [5.0, 1.0], rtol=0.0, atol=1.0e-15
        )
        with self.assertRaises(ValueError):
            sample(q[:-1], u[:-1], 0.2)
        with self.assertRaises(ValueError):
            sample(q, u, 1.1)

    def test_last_step_response_requires_original_source(self):
        base = json.loads((PREVIOUS / "boundary.json").read_bytes())["paths"][
            "limit135"
        ]
        self.assertEqual(response(base)["attempts"], 30)
        base["sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            response(base)
