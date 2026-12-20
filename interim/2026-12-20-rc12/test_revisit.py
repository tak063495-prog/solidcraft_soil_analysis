"""Prohibit using a final-only derivative at an earlier step."""

import unittest

from revisit import HERE, c, pair


class Revisit(unittest.TestCase):
    def setUp(self):
        self.now = {
            "last": 882,
            "side": "plus",
            "items": {"870": [1, 2, 3, 4]},
            "centered": True,
            "target_only": True,
        }
        self.uniform = {"last": 878, "side": "plus", "items": {"870": [5, 6, 7, 8]}}

    def test_uniform(self):
        self.assertEqual(pair(self.now, self.uniform, 870, 875), [1, 2, 7, 8])
        self.assertEqual(pair(self.now, self.now, 870, 882), [1, 2, 3, 4])

    def test_wrong_destination(self):
        for j in (870, 875, 881, 883):
            with self.assertRaises(ValueError):
                pair(self.now, self.now, 870, j)

    def test_wrong_side(self):
        with self.assertRaises(ValueError):
            pair(self.now, {**self.uniform, "side": "minus"}, 870, 875)

    def test_coverage(self):
        for side in ("plus", "minus"):
            doc = c.load(HERE / f"prefix-{side}.json")
            self.assertEqual(doc["side"], side)
            self.assertEqual([r["step"] for r in doc["steps"]], list(range(865, 883)))
            for row in doc["steps"]:
                self.assertEqual(len(row["incoming"]), 25)
                self.assertLessEqual(row["after"], row["before"])
            self.assertLess(doc["steps"][-1]["after"], doc["steps"][-1]["before"])
