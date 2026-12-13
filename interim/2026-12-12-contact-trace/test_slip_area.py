import json
import math
import unittest

import numpy as np
from slip_area import CASES, DEPTH, HERE, accumulate, classify, measure, patches
from trace_bound import chain


class ClosedSurface(unittest.TestCase):
    def test_published_intervals_round_both_signs_outward(self):
        values = {}
        saved = json.loads((HERE / "slip-area.json").read_bytes())
        for label in CASES:
            series = saved[label]
            passive = json.loads((HERE / f"{label}-passive.json").read_bytes())
            for row, points in zip(series["rows"], passive["support"], strict=True):
                assert row["step"] == points["step"]
                n = series["total_units_per_m2"]
                values.setdefault(row["step"], []).append(
                    (
                        row["lower"] * 100 / n,
                        row["upper"] * 100 / n,
                        row["midpoint_min_m"] * 1e6,
                        row["midpoint_max_m"] * 1e6,
                        points["positive_min"],
                        points["positive_max"],
                    )
                )

        def display(lo, hi):
            if lo == hi == 0:
                return "0"
            return (
                f"{math.floor(lo * 1000) / 1000:.3f}〜{math.ceil(hi * 1000) / 1000:.3f}"
            )

        entries = (HERE / "AREA.ja.md").read_text(encoding="utf8").splitlines()
        seen = []
        for line in entries:
            if not line.startswith("| 8"):
                continue
            name, area, center, count = line.strip("| ").split(" | ")
            step = int(name[:3])
            seen.append(step)
            lo, hi, left, right, n_min, n_max = zip(*values[step], strict=True)
            self.assertEqual(area, display(min(lo), max(hi)))
            self.assertEqual(center, display(min(left), max(right)))
            self.assertEqual(int(count), min(n_min))
            self.assertEqual(int(count), max(n_max))
        self.assertEqual(seen, [829, 830, 832, 838, 839, 840, 848, 856])

    def setUp(self):
        self.root, self.children = patches()
        self.depth = 6
        self.mask = np.zeros(2 * 4**self.depth, bool)
        self.jumps = np.zeros((2, 15, 3))
        self.jumps[:, :, 2] = -0.001
        self.x = (
            np.array(chain.face.base.prev.ALPHA)
            / 4
            @ np.array([[0, 0], [0, 1], [1, 1]])
        )

    def update(self, radius=0):
        return accumulate(
            self.mask, self.jumps, radius, self.root, self.children, self.depth
        )

    def test_no_false_separation_for_opposing_slip(self):
        # Opposite sides exceed the disk but the segment between them crosses zero.
        # |x - 0.5| > 0.25 over exactly half the area.
        self.jumps[:, :, 0] = (self.x.T - 0.5) * 0.006
        inside, outside, closed = classify(self.root, self.jumps[0], 0.0)
        self.assertTrue(closed[0])
        self.assertFalse(inside[0] or outside[0])
        row = self.update()
        self.assertLessEqual(row["lower"], self.mask.size // 2)
        self.assertGreaterEqual(row["upper"], self.mask.size // 2)

    def test_analytic_half_plane_and_disjoint_reversal(self):
        self.jumps[:, :, 0] = (1 + self.x.T) * 0.001
        first = self.update()
        self.assertLess(first["lower"], self.mask.size // 2)
        self.assertGreater(first["upper"], self.mask.size // 2)
        self.assertLessEqual(first["upper"] - first["lower"], self.mask.size / 32)
        self.jumps[:, :, 0] = (2 - self.x.T) * 0.001
        second = self.update()
        self.assertEqual(first["lower"], second["lower"])
        self.assertEqual(first["upper"], second["instantaneous_candidates"])
        self.assertEqual(second["upper"], self.mask.size)

    def test_unload_can_retain_old_slip(self):
        self.assertEqual(self.update()["upper"], 0)
        self.jumps[0, :, 0] = 0.002
        self.assertEqual(self.update()["lower"], self.mask.size // 2)
        self.jumps[0, :, 0] = 0.0
        row = self.update()
        self.assertEqual(
            row,
            {"lower": 0, "instantaneous_candidates": 0, "upper": self.mask.size // 2},
        )

    def test_uncertain_state_and_loss_of_closure(self):
        self.jumps[:, :, 0] = 0.001501
        self.assertEqual(self.update()["lower"], self.mask.size)
        self.assertEqual(self.update(1e-5)["lower"], 0)
        self.jumps[:, :, 2] = 0.0
        with self.assertRaisesRegex(AssertionError, "closure"):
            self.update()

    def test_historical_bounds_and_midpoint(self):
        saved = json.loads((HERE / "slip-area.json").read_bytes())
        for label in CASES:
            fine = saved[label]
            self.assertIsNone(fine["full_history_relative_upper"])
            self.assertEqual(fine["depth"], DEPTH)
            self.assertEqual(fine["total_units_per_m2"], 2 * 4**DEPTH)
            self.assertEqual(fine["midpoint_nodes"], [76, 152])
            coarse = measure(label, depth=7)
            factor = 4 ** (DEPTH - 7)
            previous = 0
            for a, b in zip(fine["rows"], coarse["rows"], strict=True):
                self.assertEqual(a["step"], b["step"])
                self.assertLessEqual(b["lower"] * factor, a["lower"])
                self.assertLessEqual(a["lower"], a["instantaneous_candidates"])
                self.assertLessEqual(a["instantaneous_candidates"], a["upper"])
                self.assertLessEqual(a["upper"], b["upper"] * factor)
                self.assertGreaterEqual(a["upper"], previous)
                previous = a["upper"]
                self.assertEqual(a["midpoint_min_m"], b["midpoint_min_m"])
                self.assertEqual(a["midpoint_max_m"], b["midpoint_max_m"])
                self.assertEqual(a["lower"] > 0, a["step"] >= 830)
                self.assertEqual(a["midpoint_min_m"] > 0, a["step"] >= 830)
                if a["step"] == 832:
                    n = fine["total_units_per_m2"]
                    self.assertGreater(a["lower"] / n, 0.01110)
                    self.assertLess(a["upper"] / n, 0.01130)
                    self.assertGreater(a["midpoint_min_m"], 1.112e-6)
                    self.assertLess(a["midpoint_max_m"], 1.113e-6)


if __name__ == "__main__":
    unittest.main()
