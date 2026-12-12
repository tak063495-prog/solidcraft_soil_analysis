import json
import unittest

import numpy as np
from return_grid import HERE, cohort, dots, report


class PathComparison(unittest.TestCase):
    def test_first_new_not_reentry(self):
        x = np.array([[-1, 0, 0], [1, 0, 1], [-1, -1, 1], [-1, 0, -1]])
        r = cohort(np.array([0, 0.1, 0.2, 1.0]), x)
        self.assertEqual(r["negative_counts"], [2, 2])
        self.assertEqual(r["entry_points"], [0])
        self.assertEqual(
            {k: v["right"] for k, v in r["first_new"].items()}, {"1": 0.2, "2": 1.0}
        )

    def test_adjacent_dot_under_rotation_and_translation(self):
        rng = np.random.default_rng(1024)
        v = rng.normal(size=(3, 40, 32, 3))
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        np.testing.assert_allclose(dots(v @ q + v[0]), dots(v), atol=1e-13)
        np.testing.assert_allclose(dots(v[::-1]), dots(v), atol=1e-13)
        x = v[..., 0]
        np.testing.assert_array_equal(dots(x), (x[0] - x[1]) * (x[1] - x[2]))
        with self.assertRaises(ValueError):
            dots(v[:2])

    def test_both_replays(self):
        data = report(HERE / "return-grid.npz")
        self.assertEqual(data, json.loads((HERE / "return-grid.json").read_bytes()))
        prior = json.loads(
            (
                HERE.with_name("2026-11-29-remaining-p22") / "c01/original/origins.json"
            ).read_bytes()
        )
        for name, row in data["records"].items():
            p = row["original"]
            self.assertEqual(p["entry_points"], prior[name]["entry_points"])
            self.assertEqual(
                p["negative_counts"], prior[name]["entry_and_later_counts"]
            )
            self.assertEqual(
                {k: x["right"] for k, x in p["first_new"].items()},
                prior[name]["first_new"],
            )
            self.assertEqual(p["endpoints"], prior[name]["endpoints"])
            self.assertGreaterEqual(row["matched_positive_progress_count"], 256)


if __name__ == "__main__":
    unittest.main()
