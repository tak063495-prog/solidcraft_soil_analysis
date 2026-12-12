"""Replay the three observed histories and check the split and crossing identities."""

import math
import unittest

import numpy as np

from verify import report
import tri6_history as study


class History(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = study.HERE / "history"
        cls.log = study.load(cls.folder / "replay.json")
        cls.series = study.load(study.HERE / "series.json")
        cls.results = study.compare(cls.folder, cls.log)
        cls.records = {r["sha256"]: r for r in report("wet")["runs"]}

    def test_all_native_integrals_match_stage_endpoints(self):
        for name in study.CASES:
            meta = self.series["cases"][name]
            record = self.log["cases"][name]
            self.assertEqual(meta["stable_sha256"], record["stable_sha256"])
            errors = record["maximum_absolute_difference"]
            self.assertLess(errors["jump_m"], 1e-13)
            self.assertLess(errors["traction_kpa"], 1e-8)
            self.assertLess(errors["plastic_slip_m"], 1e-13)
            rows = record["native_history"]
            self.assertEqual(len(rows), 28)
            for count, low, high, more, less, *status in rows:
                self.assertEqual(sum(status), meta["points"])
                self.assertEqual(less, 0)
                self.assertGreaterEqual(count, low * meta["points"])
                self.assertLessEqual(count, high * meta["points"])
            with np.load(self.folder / (name + ".npz"), allow_pickle=False) as data:
                self.assertEqual(data["counts"].shape, (28, meta["points"]))
                targets = [
                    f["metrics"][0]["signed_m3"]
                    for f in self.records[meta["sha256"]]["frames"]
                ]
                np.testing.assert_allclose(
                    data["integral"][data["clock"][:, 1] == 1],
                    targets,
                    rtol=0,
                    atol=1e-14,
                )

    def compare(self, a, b):
        if isinstance(a, dict):
            self.assertEqual(a.keys(), b.keys())
            for k, v in a.items():
                self.compare(v, b[k])
        elif isinstance(a, list):
            for actual, saved in zip(a, b, strict=True):
                self.compare(actual, saved)
        elif isinstance(a, float):
            self.assertTrue(math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-17), (a, b))
        else:
            self.assertEqual(a, b)

    def test_reproduce_partition_and_return_event(self):
        self.compare(self.results, self.log["differences"])
        for name, early in zip(study.CASES, [19, 112, 2019], strict=True):
            row = self.results[name]
            event = row["native_recontact"]
            self.assertEqual(event["early"], early)
            self.assertEqual(
                self.log["cases"][name]["native_history"][-4][3],
                self.series["cases"][name]["points"],
            )
            self.assertGreater(max(row["minimum_partition_difference_m3"]), 2e-8)
            if name != study.COMMON:
                self.assertEqual(len(row["return_increments"]), 4)
                self.assertGreater(
                    row["return_increments"][1]["total_m3"],
                    20 * row["return_increments"][0]["total_m3"],
                )
                self.assertEqual(
                    row["frames"]["cross_m6"] > 0, name == "wet-symmetric-6"
                )
                self.assertTrue(all(x[4] == 0 for x in row["fixed_history"]))

    def test_invalid_counts_and_nonclosing_path(self):
        with np.load(self.folder / "wet-legacy-4.npz", allow_pickle=False) as saved:
            data = dict(saved)
        data["counts"][0, 0] = 0
        with self.assertRaises(ValueError):
            study.replay(data, data["u"])
        u = data["u"].copy()
        u[-1] = u[-5]
        with self.assertRaises(ValueError):
            study.recontact(data, u, data["integral"], np.zeros((32, 3)))


if __name__ == "__main__":
    unittest.main()
