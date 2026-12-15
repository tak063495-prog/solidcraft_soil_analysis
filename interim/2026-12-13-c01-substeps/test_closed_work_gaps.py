"""Tests for the attribution of dissipated work at common load coordinates."""

import math
import unittest

import numpy as np
from closed_work_gaps import (
    BASE_SHA,
    CAP_SHA,
    COUNT,
    END,
    GRID,
    OUT,
    POINTS,
    START,
    profile,
    read,
    split_change,
)


class AcceptedSteps(unittest.TestCase):
    def test_preserve_internal_boundaries_and_order(self):
        times = [(240 + i / 4) / GRID for i in range(1, 5)]
        self.assertEqual(profile(times, 241, 512, 32)["widths_times_N"], [0.5] * 4)
        self.assertEqual(
            profile(times, 241, 512, 32)["squared_width_per_floor"], 1 / 32
        )
        with self.assertRaisesRegex(ValueError, "skipped"):
            profile([times[-1]], 241, 512, 32)
        with self.assertRaisesRegex(ValueError, "unordered"):
            profile([times[1], times[0], times[-1]], 241, 512, 32)
        with self.assertRaisesRegex(ValueError, "controls"):
            profile(times, 241, 512, 0)

    def test_contributions_include_earlier_stages(self):
        # A change of 2 at the end of shear persists for all 256 samples.
        x = np.zeros((2, 2, COUNT, POINTS), dtype=object)
        x[1, 0, 2 * GRID - 1 :, 0] = 2
        # Another change of 1 in the last recontact interval on the finer level.
        x[1, 1, END - 1 :, 0] = 1
        x[1, 1, END:, 0] = 3
        r = split_change(x, 1, "recontact")
        self.assertEqual(r["total"], 4 * (GRID - 1) + 1)
        self.assertEqual(r["parts"]["shear"], [4 * (GRID - 1) + 2, 0])
        self.assertEqual(r["parts"]["closed_tail"], [0, -1])
        self.assertNotIn("reverse", r["parts"])
        self.assertEqual(
            split_change(x, 1, "common")["total"],
            4 * (END - 2 * GRID) + 1 + COUNT - END,
        )

    def test_contributions_use_signed_level_changes(self):
        x = np.zeros((2, 2, COUNT, POINTS), dtype=object)
        x[0, 0, START:, 1] = 4
        x[1, 0, START:, 1] = 5
        x[1, 1, START:, 1] = 3
        r = split_change(x, 8, "recontact")
        self.assertEqual(r["levels"], [6 * GRID, -18 * GRID])
        self.assertEqual(r["denominator_power"], 6)
        self.assertEqual(r["total"], -12 * GRID)
        self.assertEqual(r["parts"]["all_open"], r["levels"])
        with self.assertRaisesRegex(ValueError, "window"):
            split_change(x, 8, "unknown")

    def test_archive_profiles(self):
        report = read(OUT)
        self.assertEqual(report["sources"], [BASE_SHA, CAP_SHA])
        self.assertEqual(
            report["contact"]["samples"], {"all_open": 228, "partial": 5, "closed": 23}
        )
        for n, entry in report["levels"].items():
            rows = entry["intervals"]
            self.assertEqual([r["end"] for r in rows], list(range(229, 257)))
            for r in rows:
                for key in ("baseline", "capped"):
                    profile = r[key]
                    self.assertEqual(len(profile["widths_times_N"]), profile["steps"])
                    self.assertEqual(
                        math.fsum(profile["widths_times_N"]), int(n) / GRID
                    )
                if r["end"] >= 241:
                    self.assertEqual(r["same_widths"], n != "256")
                    self.assertEqual(r["positive" if n == "256" else "negative"], 32)
            self.assertEqual(
                [
                    sum(r[q]["steps"] for r in rows[-16:])
                    for q in ("baseline", "capped")
                ],
                {"256": [48, 32], "512": [64, 64], "1024": [128, 128]}[n],
            )

    def test_archive_sign_reversal(self):
        results = read(OUT)["work"]
        for pair, scopes in results.items():
            for label, record in scopes.items():
                levels = list(map(sum, zip(*record["parts"].values(), strict=True)))
                self.assertEqual(levels, record["levels"])
                self.assertEqual(sum(levels), record["total"])
                delta = record["after"] ** 2 - record["before"] ** 2
                self.assertTrue(
                    math.isclose(
                        delta,
                        record["total"] / 2 ** record["denominator_power"],
                        rel_tol=1e-11,
                    )
                )
                self.assertEqual(delta < 0, pair == "fine" and label == "common")
                if pair == "coarse":
                    self.assertEqual(
                        sum(record["parts"]["closed_tail"]) < 0, label == "recontact"
                    )
