"""Guard equal-strength comparisons and the difference between completion and partial progress."""

import json
import unittest

import numpy as np
from gravity import FACTORS, HERE, MESH, compare_pair
from matched_gravity import matched


class Gravity(unittest.TestCase):
    def test_pair(self):
        x = np.ones((661, 2))
        coarse = {
            "factor": 1.23,
            "steps": 16,
            "sha256": "a",
            "rust": {"progress": 1},
            "history": [[0.0625], [1]],
        }
        fine = {**coarse, "steps": 32, "sha256": "b", "history": [[0.03125], [1]]}
        self.assertEqual(compare_pair((coarse, x), (fine, 2 * x))["relative"], 0.5)
        with self.assertRaisesRegex(ValueError, "distinct"):
            compare_pair((coarse, x), ({**fine, "factor": 1.24}, x))
        with self.assertRaisesRegex(ValueError, "identical"):
            compare_pair((coarse, x), ({**fine, "history": [[0.0625, 1], [1, 1]]}, x))
        fine["rust"] = {"progress": 0.999999}
        self.assertIsNone(compare_pair((coarse, x), (fine, x)))

    def test_check_every_bisected_step(self):
        src = json.loads((HERE / "gravity.json").read_bytes())["paths"]["cross124s16k0"]
        fine = json.loads((HERE / "bisected.json").read_bytes())["refined"]
        x = np.ones((661, 2))
        self.assertEqual(matched((src, x), (fine, x))["relative"], 0.0)
        fine["history"].pop(0)
        with self.assertRaisesRegex(ValueError, "midpoint"):
            matched((src, x), (fine, x))

    def test_verified_progress(self):
        data = json.loads((HERE / "gravity.json").read_bytes())
        self.assertEqual(data["mesh"], MESH)
        self.assertEqual(len(data["paths"]), 2 * len(FACTORS))
        for f in FACTORS:
            pair = []
            for n in (16, 32):
                path = data["paths"][f"cross{f}s{n}k0"]
                self.assertEqual((path["factor"], path["steps"]), (f / 100, n))
                rust = path["rust"]
                self.assertEqual(len(path["history"]), rust["increments"])
                self.assertLess(rust["relative_free_residual"], 1e-9)
                self.assertLess(rust["reaction_error_kn"], 1e-6)
                self.assertLess(rust["stress_error_kpa"], 1e-8)
                p = 0
                for q, _, gap in path["history"]:
                    self.assertTrue(0 < q - p <= 1 / n)
                    self.assertTrue(0 <= gap < 1e-9)
                    p = q
                self.assertEqual(rust["progress"], p)
                pair.append(p == 1.0)
            self.assertEqual(pair, [f <= 124, f <= 123])
            self.assertEqual(data["differences"][str(f)] is not None, all(pair))
        self.assertLess(data["differences"]["123"]["relative"], 0.009)
