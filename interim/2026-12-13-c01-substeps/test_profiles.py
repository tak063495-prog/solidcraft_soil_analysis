"""Numerical checks for the offline C-01 field review."""

import unittest

import numpy as np

from profiles import GRID, STAGES, SIZE, detail, previous, render, summarize
from assess import metric


class Profiles(unittest.TestCase):
    def test_historical_controls_are_distinct(self):
        first, old = previous("original")
        second, other = previous("alternate")
        self.assertNotEqual(first, second)
        self.assertEqual(
            [sum(x["meets"] for x in s.values()) for s in (old, other)], [11, 17]
        )
        for p in old, other:
            self.assertLess(p["plastic_slip"]["cosine"], 0.0)

    def test_cancellation_across_stages_and_peak_location(self):
        a, b, c = [np.zeros((len(STAGES) * GRID, 4, 3)) for _ in range(3)]
        # First stage contributes +2, last -3 to the global inner product.
        a[0, 3, 2] = 3.0
        b[0, 3, 2] = 1.0
        a[-1, 2, 0] = -2.0
        b[-1, 2, 0] = 1.0
        data = (a, b, c)
        row = {"common": metric("u", *data), "by_stage": {}}
        for j, s in enumerate(STAGES):
            row["by_stage"][s] = dict(
                points=GRID,
                **metric("u", *(v[j * GRID : (j + 1) * GRID] for v in data)),
            )
        result = summarize("u", data, row)
        first, last = result["stages"][0], result["stages"][-1]
        self.assertAlmostEqual(first["contribution"], 2 / np.sqrt(26))
        self.assertAlmostEqual(last["contribution"], -3 / np.sqrt(26))
        self.assertAlmostEqual(result["common"]["cosine"], -1 / np.sqrt(26))
        self.assertFalse(result["common"]["meets"])
        self.assertEqual(first["blocks"][0], [2.0, 1.0, 2.0])
        self.assertEqual(len(first["blocks"]), GRID // SIZE)
        self.assertEqual(last["blocks"][-1], [3.0, 1.0, -3.0])
        self.assertEqual(
            last["peak"],
            dict(
                sample=256,
                point=2,
                component=0,
                values=[-2.0, 1.0, 0.0],
                difference=2.0,
            ),
        )
        self.assertIsNone(result["stages"][1]["peak"])
        row["by_stage"][STAGES[-1]]["cosine"] = 1.0
        with self.assertRaisesRegex(ValueError, "cosine drift"):
            summarize("u", data, row)

    def test_single_zero_norm_does_not_imply_identical(self):
        left = np.ones((GRID, 32))
        right = np.zeros_like(left)
        values = [left, right, right]
        row = detail("gap", values, dict(points=GRID, **metric("gap", *values)))
        self.assertIsNone(row["cosine"])
        self.assertIsNone(row["peak"]["component"])
        self.assertFalse(row["meets"])
        self.assertEqual(row["trend"], "undefined")

    def test_classifications_are_counted(self):
        data = [np.zeros((GRID, 32), dtype=np.uint8) for _ in range(3)]
        data[1][-1, -1] = 1
        row = detail(
            "contact_status", data, dict(points=GRID, meets=False, mismatches=[1, 1])
        )
        self.assertNotIn("blocks", row)
        self.assertEqual(row, dict(meets=False, mismatches=[1, 1]))

    def test_render_prevents_embedded_end_tags_and_non_finite_values(self):
        self.assertNotIn(
            "</script><script>alert", render({"s": "</script><script>alert"})
        )
        with self.assertRaises(ValueError):
            render({"n": float("inf")})
