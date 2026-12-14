import unittest

import numpy as np
from compare import load
from depth_history import SUMMARY, collect, summarize


class DepthHistory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.meta, cls.sites, data = collect()
        cls.frames = np.frombuffer(data, "<f8").reshape(29, 3321, 3, 2)

    def test_all_pairs_match_each_checkpoint_and_retained_hold(self):
        info = self.meta
        self.assertEqual(info, load(SUMMARY))
        self.assertEqual(len({n for p in self.sites for n in p["nodes"]}), 9963)
        self.assertEqual(
            sorted(p["ref"] for p in self.sites if p["ref"]), list(range(1, 662))
        )
        refs = [i for i, p in enumerate(self.sites) if p["ref"]]
        for t, (field, row) in enumerate(zip(self.frames, info["steps"], strict=True)):
            self.assertEqual(row["step"], 4068 + t)
            diff = field[:, :, None, :] - field[:, None, :, :]
            gap = np.sqrt(np.sum(diff**2, axis=-1)).max(axis=(1, 2))
            self.assertAlmostEqual(gap.max() * 1e3, row["gap_mm"])
            self.assertEqual(row["above"], np.sum(gap > info["max_m"] * 0.01))
            self.assertEqual(row["reference_above"], 1)
            self.assertAlmostEqual(
                gap[refs].max() / info["max_m"], row["reference_max"]
            )
            self.assertEqual(row["pair"], [0, 2])
            self.assertEqual(self.sites[gap.argmax()]["ref"], 102)
        self.assertAlmostEqual(info["steps"][0]["gap_mm"], 0.16400972744522424)
        self.assertAlmostEqual(
            info["steps"][-1]["ratio"],
            info["scores"]["depth_displacement_variation_over_max"],
        )

    def test_second_site_is_an_adjacent_midside_node(self):
        k = next(
            i for i, p in enumerate(self.sites) if p["x"] == 30.6125 and p["z"] == 0.5
        )
        p = self.sites[k]
        self.assertIsNone(p["ref"])
        self.assertEqual(p["nodes"], [2678, 2679, 2680])
        self.assertFalse(any(p["fixed"] + p["corner"]))
        self.assertEqual(p["elements"], [3, 4, 3])
        original = next(p for p in self.sites if p["ref"] == 102)
        self.assertEqual(original["nodes"], [121, 2671, 982])
        self.assertEqual(original["elements"], [4, 3, 8])
        self.assertFalse(any(original["fixed"]))
        gap = np.linalg.norm(self.frames[:, k, 0] - self.frames[:, k, 2], axis=-1)
        self.assertEqual(
            (np.flatnonzero(gap > self.meta["max_m"] * 0.01) + 4068).tolist(),
            list(range(4092, 4097)),
        )
        self.assertEqual([r["above"] for r in self.meta["steps"]], [1] * 24 + [2] * 5)
        self.assertAlmostEqual(gap[-1] / self.meta["max_m"], 0.010452, places=6)

    def test_middle_plane_and_exact_limit(self):
        f = np.zeros((3, 3, 2))
        f[0, 1] = [0.01, 0]
        f[2, 1] = [0.012, 0.016]
        r = summarize(f, [0, 1], 1)
        self.assertEqual(r["site"], 2)
        self.assertAlmostEqual(r["reference_max"], 0.01)
        self.assertAlmostEqual(r["ratio"], 0.02)
        self.assertEqual((r["above"], r["reference_above"]), (1, 0))
        self.assertIn(1, r["pair"])
