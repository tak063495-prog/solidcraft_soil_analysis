"""Hold the reference out of the refinement and preserve all failed counts."""

import copy
import json
import unittest

from entry import HERE
from terminal_partitions import COUNT, ERROR, LEVELS, LIMIT, compare, score, summary


def example():
    item = {"id": "example", "point": 351, "count": 1}
    state = {
        "preconsolidation_pressure_kpa": 1.0,
        "effective_stress_compression_positive_kpa": [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
    }
    answer = {"update": {"state": state}, "tangent_column_major": [1.0] * 36}
    series = {f: {**copy.deepcopy(answer), "error": None} for f in (*LEVELS, 128, 256)}
    series[1] = {"error": ERROR}
    output = {
        **item,
        "index": 0,
        "selected": answer,
        "attempts": [
            {"substeps": 1, "error": ERROR, "change": None},
            {"substeps": 2, "error": None, "change": None},
            {
                "substeps": 4,
                "error": None,
                "change": {"stress": 0.0, "tangent": 0.0, "pressure": 0.0},
            },
        ],
    }
    return item, output, series


class TerminalPartitions(unittest.TestCase):
    def test_reference_is_held_out(self):
        item, output, series = example()
        row = compare(0, item, output, series)
        self.assertEqual((row["factor"], row["requested"]), (4, 7))
        self.assertEqual(row["failed_factors"], [1])
        series[256]["tangent_column_major"][11] = 1.1
        row = compare(0, item, output, series)
        self.assertEqual(row["factor"], 4)
        self.assertGreater(row["selected_vs_256"]["tangent"], LIMIT)
        self.assertEqual(score([row], "selected_vs_256")["outside"], [351])
        series[256] = {"error": ERROR}
        row = compare(0, item, output, series)
        self.assertEqual(row["factor"], 4)
        for key in ("128_vs_256", "selected_vs_256"):
            result = score([row], key)
            self.assertEqual(result["within"], 0)
            self.assertEqual(result["unavailable"], [351])

    def test_unselected_point_is_counted(self):
        item, output, series = example()
        output["selected"] = None
        output["attempts"] = []
        for f in LEVELS:
            series[f] = {"error": ERROR}
            output["attempts"].append({"substeps": f, "error": ERROR, "change": None})
        row = compare(0, item, output, series)
        self.assertIsNone(row["factor"])
        self.assertEqual(row["requested"], 127)
        self.assertEqual(score([row], "selected_vs_256")["unavailable"], [351])

    def test_missing_points_or_original_stop(self):
        with self.assertRaises(ValueError):
            summary(1997, [], [])
        with self.assertRaisesRegex(ValueError, "rejection"):
            summary(
                1997,
                [{"point": i, "original_error": None} for i in range(COUNT)],
                [0] * COUNT,
            )

    def test_retained_partition_results(self):
        data = json.loads((HERE / "evidence/terminal-partitions.json").read_bytes())
        self.assertEqual(data["global_trials_added"], 0)
        self.assertEqual(data["reference_factor"], 256)
        self.assertEqual(data["limit"], 1e-3)
        self.assertEqual(
            {k: r["errors"] for k, r in data["fixed"].items() if r["errors"]}, {"1": 2}
        )
        self.assertEqual([g["trial"] for g in data["groups"]], [1997, 1998])
        for group in data["groups"]:
            self.assertEqual(
                group["choices"], {"2": 1238, "4": 34, "8": 14, "16": 6, "32": 4}
            )
            self.assertEqual(group["requested_substeps"], 4846)
            (stop,) = group["original_failures"]
            self.assertEqual(
                (stop["point"], stop["factor"], stop["original_error"]),
                (351, 32, ERROR),
            )
            self.assertIsNone(group["point_272"]["original_error"])
            for key in ("selected_vs_256", "128_vs_256"):
                self.assertEqual(group[key]["within"], COUNT)
                self.assertTrue(
                    all(p["value"] <= LIMIT for p in group[key]["peak"].values())
                )
