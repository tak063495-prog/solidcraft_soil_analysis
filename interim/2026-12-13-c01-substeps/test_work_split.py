"""Check both exact work decompositions and the five saved route reports."""

import math
import unittest
from fractions import Fraction

import numpy as np
from work_split import HERE, PAIRS, SOURCES, breakdown, exact_sum, parts, read, sha
from work_vectors import REFERENCE, faces, split


class SplitTest(unittest.TestCase):
    def test_exact_sum_retains_odd_length_and_cancellation(self):
        terms = [Fraction((-1) ** k, k**2 + 1) for k in range(101)]
        self.assertEqual(exact_sum(iter(terms)), sum(terms))
        self.assertEqual(exact_sum(terms + [-sum(terms)]), 0)
        self.assertEqual(exact_sum([]), 0)

    def test_symmetric_identity(self):
        self.assertEqual(parts(6, 10, 3, 5), (4, 0, 0))
        self.assertEqual(parts(6, 10, 4, 4), (0, 4, 0))
        self.assertEqual(parts(0, 7, 0, 3), (0, 0, 7))
        self.assertEqual(parts(7, 0, 3, 0), (0, 0, -7))
        self.assertEqual(parts(7, 0, 0, 0), (0, 0, -7))
        result = parts(3, 7, 2, 3)
        self.assertEqual(result, (Fraction(23, 12), Fraction(25, 12), 0))
        self.assertEqual(result, tuple(-x for x in parts(7, 3, 3, 2)))
        with self.assertRaises(ValueError):
            parts(0, 1, -1, 0)

    def test_opposite_level_signs_and_exact_balance(self):
        w = np.array(
            [[[[1], [2], [4]], [[2], [3], [5]]], [[[1], [3], [7]], [[2], [3], [4]]]],
            dtype=object,
        )
        self.assertEqual(w.shape, (2, 2, 3, 1))
        ans = breakdown(w, 2, w * 3)
        self.assertEqual(ans["squared_change"], (0 + 9 - 1 - 1) / 4)
        self.assertEqual(ans["terms"], [7 / 4, 0, 0])
        self.assertEqual(ans["points"], [ans["terms"]])
        w[0, 0, 1, 0] = 0
        with self.assertRaisesRegex(ValueError, "invalid slip"):
            breakdown(w, 2, w)

    def test_vector_product_and_counterexample(self):
        t = np.zeros((2, 2, 2, 1, 3), dtype=object)
        p = t.copy()
        t[0, 0, :, :, 0] = 2
        t[1, 0, :, :, 0] = 4
        p[0, 0, 1, 0, 0] = 1
        p[1, 0, 1, 0, 0] = 3
        a, b = faces(t, p)
        self.assertEqual((a[0, 0, 0], b[0, 0, 0]), (24, 16))
        # Products change by 10. Endpoint work changes by only 8.
        w = np.zeros(t.shape[:-1], dtype=object)
        w[0, 0, 1, 0], w[1, 0, 1, 0] = 2, 10
        row = split(w, 1, t, p, 4)
        self.assertEqual(row["terms"], [72, 48, -24])
        self.assertEqual(row["squared_change"], 96)
        with self.assertRaisesRegex(ValueError, "incompatible"):
            split(w, 3, t, p, 4)

    def test_recorded_routes(self):
        original = read(REFERENCE)
        vector = read(HERE / "work-vectors.json")
        self.assertEqual(vector["source"], sha(REFERENCE))
        self.assertEqual(set(original["routes"]), set(SOURCES) | {"opening-75"})
        for report in (original, vector):
            self.assertEqual(
                report["routes"]["original"], report["routes"]["alternate"]
            )
        for key, record in original["routes"].items():
            for pair in PAIRS:
                a = record["pairs"][pair]
                b = vector["routes"][key][pair]
                self.assertEqual(a["squared_change"], b["squared_change"])
                self.assertGreater(a["squared_change"], 0)
                self.assertGreater(a["terms"][1] / a["squared_change"], 0.9999)
                self.assertGreater(b["terms"][2] / b["squared_change"], 0.9999)
                self.assertEqual(sum(row["unpaired"] for row in a["intervals"]), 0)
                for item in (a, b):
                    for group in (
                        item["points"],
                        [v["terms"] for v in item["intervals"]],
                    ):
                        for values, target in zip(
                            zip(*group, strict=True), item["terms"], strict=True
                        ):
                            self.assertTrue(
                                math.isclose(
                                    math.fsum(values),
                                    target,
                                    rel_tol=1e-10,
                                    abs_tol=1e-27,
                                )
                            )
                    self.assertTrue(
                        math.isclose(
                            math.fsum(item["terms"]),
                            item["squared_change"],
                            rel_tol=1e-13,
                        )
                    )
