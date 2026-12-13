import unittest
from copy import deepcopy

from batch import HERE, ORDER, PC, STRESS
from native_partition import GROUPS, read, samples, verify


class NativePartitionTests(unittest.TestCase):
    def test_example_is_normalized_failure(self):
        example = HERE.parents[1] / "examples/mcc-midpoint-study.jsonl"
        self.assertEqual(read(example), samples(None, "p9")[4])

    def test_published_results_agree_with_fixed_partitions(self):
        report = read(HERE / "native-partition.json")
        self.assertEqual(report["limit"], 1e-3)
        self.assertEqual(report["denominator"], 256)
        self.assertEqual(set(report["groups"]), set(GROUPS))
        scores = (
            read(HERE / "doubling.json")["groups"]["all"],
            read(HERE / "entry-doubling.json")["scores"],
            read(HERE / "other-points.json")["groups"]["all"],
        )
        for group, reference, stopped in zip(GROUPS, scores, (112, 0, 0), strict=True):
            with self.subTest(group=group):
                row = report["groups"][group]
                self.assertEqual(row["base_failures"], stopped)
                self.assertEqual(row["choices"], reference["selections"])
                self.assertEqual(row["examples"], reference["count"])
                selected = reference["methods"]["selected"]
                self.assertEqual(row["peak"], selected["maximum"])
                for key in ("requested_substeps", "within_target"):
                    self.assertEqual(row[key], selected[key])

    def setUp(self):
        self.item = {"id": "a", "point": 7, "count": 3}
        self.choice = {
            "update": {"state": {STRESS: [2.0] * 6, PC: 1.0}},
            ORDER: [1.0] * 36,
        }
        self.records = {
            1: {"error": "stop"},
            **{n: dict(self.choice, error=None) for n in (2, 4, 256)},
        }
        self.delta = {"stress": 0.0, "pressure": 0.0, "tangent": 0.0}
        self.output = {
            "id": "a",
            "point": 7,
            "index": 0,
            "attempts": [
                {"substeps": 3, "error": "stop", "change": None},
                {"substeps": 6, "error": None, "change": None},
                {"substeps": 12, "error": None, "change": self.delta},
            ],
            "selected": deepcopy(self.choice),
        }

    def check(self):
        return verify(self.item, 0, self.output, self.records)

    def test_cost_includes_failed_attempt(self):
        self.assertEqual(self.check(), (4, 21, self.delta))

    def test_failure_cannot_be_erased_or_used_for_comparison(self):
        self.output["attempts"][0]["error"] = None
        with self.assertRaisesRegex(ValueError, "partition or error"):
            self.check()
        self.output["attempts"][0]["error"] = "stop"
        self.output["attempts"][1]["change"] = self.delta
        with self.assertRaisesRegex(ValueError, "crossed a failure"):
            self.check()

    def test_missing_last_attempt(self):
        self.output["attempts"].pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_incorrect_change_and_tangent(self):
        self.delta["stress"] = 1e-8
        with self.assertRaisesRegex(ValueError, "wrong partition change"):
            self.check()
        self.delta["stress"] = 0.0
        self.output["selected"][ORDER][11] = 2.0
        with self.assertRaisesRegex(ValueError, "state or tangent"):
            self.check()
