import copy
import unittest

from terminal_batches import COUNT, choose_counts
from terminal_points import compare_points, validated


class TerminalBatches(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = validated()

    def test_same_original_stops_and_actual_reductions(self):
        self.assertEqual(len(self.data), 2)
        outliers = []
        for group in self.data:
            rows = group["points"]
            self.assertIsNone(rows[351][2])
            self.assertIsNotNone(rows[272][2])
            changed = compare_points(rows, "stops")
            complete = compare_points(rows, "all")
            a, b = changed["vs_256"], complete["vs_256"]
            self.assertEqual(
                (changed["final_substeps"], complete["final_substeps"]), (1405, 3110)
            )
            self.assertEqual((a["within"], b["within"]), (1237, 1296))
            self.assertEqual(a["peak"]["tangent"]["point"], 272)
            self.assertGreater(a["peak"]["tangent"]["value"], 0.33)
            self.assertLess(b["peak"]["tangent"]["value"], 0.000331)
            outliers.append(a["outside"])
        self.assertEqual(outliers[0], outliers[1])

    def test_no_missing_or_synthetic_solution(self):
        for mutation in ("missing", "wrong_stop", "fake_zero", "invalid", "factor"):
            points = copy.deepcopy(self.data[0]["points"])
            if mutation == "missing":
                points.pop()
            elif mutation == "wrong_stop":
                points[272][2] = None
            elif mutation == "fake_zero":
                points[351][2] = [0] * 3
            elif mutation == "invalid":
                points[272][3][0] = float("nan")
            else:
                points[272][1] = 1
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                compare_points(points, "all")

    def test_scope_of_intervention(self):
        rows = [
            {"point": i, "factor": 32, "original_error": None, "failed_factors": []}
            for i in range(COUNT)
        ]
        rows[351].update(original_error="failed", failed_factors=[1])
        self.assertEqual(choose_counts("all", rows), [32] * COUNT)
        f = choose_counts("stops", rows)
        self.assertEqual([i for i, x in enumerate(f) if x != 1], [351])
        rows[351]["failed_factors"].append(32)
        for mode in ("all", "stops"):
            with self.assertRaises(ValueError):
                choose_counts(mode, rows)
