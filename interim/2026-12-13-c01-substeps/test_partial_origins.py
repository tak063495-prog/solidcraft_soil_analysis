"""Protect signed carry and partial-opening attribution against lost history."""

import math
import unittest

import numpy as np
from partial_origins import (
    GRID,
    HERE,
    LEVELS,
    PAIRS,
    PARTIAL_SHA,
    PHASES,
    POINTS,
    allocate,
    breakdown,
    carry,
    closed_points,
    read,
)


class CarryTests(unittest.TestCase):
    def test_skip_observations_retains_all_earlier_increments(self):
        # Gaps 0,0 -> 3,2 yield nine in stage one and four in stage two.
        # Stage two is +6 carried from the initial change and -2 newly formed.
        w = np.zeros((2, 2, 3, 1), dtype=object)
        w[1, 0, :, 0] = [0, 3, 3]
        w[1, 1, :, 0] = [0, 0, 1]
        d = w.copy()
        phases = carry(w, 1, 1)
        self.assertEqual([p["sources"] for p in phases], [[9], [6, -2]])
        data, rows = allocate(w, 1, skip=1)
        self.assertEqual(rows, [[6, 0, 6, 0], [0, -2, -2, 4]])
        self.assertEqual(data["squared_change"], 4)
        self.assertEqual(breakdown(w, 1, d, skip=1)["terms"], [0, 0, 4])
        self.assertEqual(allocate(w, 1)[0]["squared_change"], 13)
        self.assertTrue(np.array_equal(w, d))
        for invalid in (-1, 2):
            with self.assertRaises(ValueError):
                allocate(w, 1, skip=invalid)

    def test_cancellation_across_stages_and_levels(self):
        rng = np.random.default_rng(12)
        work = rng.integers(0, 11, (2, 2, 16, 7)).astype(object)
        work[:, :, 0] = 3
        work = work.cumsum(axis=2) * (1 << 120)
        unit = 1 << 122
        phases = carry(work, unit, 3)
        for j, row in enumerate(phases):
            prefix = work[:, :, : 3 * (j + 1) + 1]
            summary, intervals = allocate(prefix, unit, skip=j * 3)
            self.assertEqual(row["change"], summary["squared_change"])
            self.assertEqual(
                row["sources"],
                [
                    sum(t[2] for t in intervals[i : i + 3])
                    for i in range(0, len(intervals), 3)
                ],
            )

    def test_identical_counts_do_not_ensure_identical_locations(self):
        status = np.ones((2, len(LEVELS), 2 * GRID + 1, POINTS), dtype=np.uint8)
        status[:, :, GRID : GRID + 3, 2] = 0
        points, first = closed_points(status)
        self.assertEqual(points, [2])
        self.assertEqual(first, [[3] * 3] * 2)
        status[1, 2, GRID, 2:4] = [1, 0]
        with self.assertRaisesRegex(ValueError, "different opening"):
            closed_points(status)

    def test_recorded_control(self):
        data = read(HERE / "partial-origins.json")
        self.assertEqual(data["comparison"], "weight_closed_slip")
        self.assertEqual(data["first_closed"], [[21] * 3] * 2)
        self.assertEqual(len(data["opened"]), 12)
        self.assertIn(11, data["opened"])
        self.assertEqual(data["accepted"]["512"][GRID + 22], [3, 3, True])
        # Even equal counts may be offset by less than 1e-6 of a sampled interval.
        for n, expected in (
            ("512", [23, 24, 25, 26, 28, 37, 49, 51, 52, 53, 58]),
            ("1024", [52, 53, 58]),
        ):
            modified = [
                i - GRID
                for i, (_, _, moved) in enumerate(data["accepted"][n], 1)
                if moved
            ]
            self.assertEqual(modified, expected)
        for pair, origin in zip(PAIRS, [63, 52], strict=True):
            close = data["pairs"][pair]["recontact"]
            self.assertEqual(close["largest_origin"], GRID + origin)
            self.assertEqual(close["largest_point"], 11)
            self.assertEqual(close["unpaired"], 0)
            self.assertLess(sum(s["change"] for s in data["pairs"][pair]["stages"]), 0)
        self.check_archive(
            data,
            read(HERE / "partial-pair.json")["control"],
            read(HERE / "partial-12.json"),
        )

    def test_doubled_open_and_recontact(self):
        data = read(HERE / "partial-double-origins.json")
        self.assertEqual(data["comparison"], "partial_double")
        weighted = read(HERE / "partial-12.json")
        report = read(HERE / "partial-double.json")
        self.assertEqual(report["reference"], PARTIAL_SHA)
        for n in LEVELS:
            compare = report["comparison"][str(n)]
            self.assertEqual(compare["common_prefix"], 2 * GRID)
            self.assertEqual(compare["first_difference"]["stage"], "open")
        for n in ("256", "512"):
            single = read(HERE / f"partial-double-{n}.json")
            self.assertIsNone(single["partial_double"]["passed"])
            self.assertEqual(
                single["partial_double"]["levels"][n],
                report["partial_double"]["levels"][n],
            )
        self.assertTrue(
            all(p["stages"][1]["sources"][0] != 0 for p in data["pairs"].values())
        )
        self.check_archive(data, weighted, report["partial_double"])

    def check_archive(self, data, before, after):
        self.assertEqual(data["weighted_sha256"], PARTIAL_SHA)
        self.assertEqual(data["stages"], list(PHASES))
        for j, source in enumerate((before, after)):
            for n in LEVELS:
                inputs = source["levels"][str(n)]
                counts = data["accepted"][str(n)]
                self.assertEqual(len(counts), 2 * GRID)
                for stage in (0, 1):
                    self.assertEqual(
                        sum(
                            row[j] for row in counts[stage * GRID : (stage + 1) * GRID]
                        ),
                        inputs["stages"][2 + stage]["accepted"],
                    )
        for name, result in data["pairs"].items():

            def agree(actual, expected):
                self.assertTrue(
                    math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-26),
                    (actual, expected),
                )

            stages = result["stages"]
            for i, row in enumerate(stages):
                self.assertEqual(len(row["sources"]), i + 1)
                agree(math.fsum(row["sources"]), row["change"])
            a, b = (
                r["fields"]["plastic_dissipation"]["common"][name + "_norm"]
                for r in (before, after)
            )
            agree(math.fsum(s["change"] for s in stages), b * b - a * a)
            close = result["recontact"]
            total = stages[1]["change"]
            self.assertEqual(
                int(close["numerators"]["total"]) / (1 << close["denominator_power"]),
                total,
            )
            self.assertEqual(len(close["intervals"]), 2 * GRID)
            for index in (2, 3):
                agree(math.fsum(r[index] for r in close["intervals"]), total)
            agree(math.fsum(close["terms"]), total)
            for group in (close["point_terms"], [r[4:] for r in close["intervals"]]):
                for data_column, target in zip(
                    zip(*group, strict=True), close["terms"], strict=True
                ):
                    agree(math.fsum(data_column), target)
