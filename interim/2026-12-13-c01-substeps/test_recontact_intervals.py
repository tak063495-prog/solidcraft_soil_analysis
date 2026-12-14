"""Test signed allocation, interval boundaries and the saved three-level comparison."""

import unittest
from fractions import Fraction

import numpy as np
from recontact_intervals import (
    CARRY,
    DIAGNOSIS,
    GRID,
    HERE,
    LATER,
    OUT,
    PHASES,
    POINTS,
    STAGES,
    START,
    after_closure,
    interval_partition,
    products,
    read,
    repeated_tail,
    scaled_dot,
    sha,
)


class IntervalTests(unittest.TestCase):
    def test_inclusive_suffix_against_independent_increment_loop(self):
        rng = np.random.default_rng(127)
        increments = rng.integers(-9, 10, size=(2, 8, 4)).astype(object)
        for earlier in range(8):
            weights = rng.integers(-5, 6, size=(2, 8 - earlier, 4)).astype(object)
            actual = products(increments, weights, earlier)
            direct = np.zeros_like(increments)
            for j in range(8 - earlier):
                for i in range(earlier + j + 1):
                    direct[:, i] += increments[:, i] * weights[:, j]
            np.testing.assert_array_equal(actual, direct)
        with self.assertRaisesRegex(ValueError, "invalid signed"):
            products(increments, weights, 6)

    def test_symmetric_decomposition_tracks_nonzero_signed_changes(self):
        values = np.zeros((2, 3, len(STAGES) * GRID, POINTS))
        values[:, :, START:, 0] = np.array([1, 2, 4])[:, None]
        values[1, 2, START + GRID - 1 :, 0] += 0.5
        values[1, 1, START + GRID + 1 :, 0] += 0.25
        idx = np.arange(GRID)
        masks = dict(
            zip(
                PHASES, (idx < 228, (idx >= 228) & (idx < 233), idx >= 233), strict=True
            )
        )

        def expected(base):
            # Initial pair differences 1 and 2. The first new observation has 1 and 2.5,
            # then 1.25 and 2.25 for the remainder of that stage and subsequent stages.
            return {
                "denominator_power_of_two": 4,
                "stages": {
                    k: {
                        "dot_numerator": str(
                            32 * GRID if base else 45 * GRID - 5 * (i == 0)
                        )
                    }
                    for i, k in enumerate(LATER)
                },
            }

        left, right = expected(True), expected(False)
        result = interval_partition(values, masks, left, right)
        back = interval_partition(values[::-1], masks, right, left)
        for name, row in result["stages"].items():
            self.assertEqual(list(row["recontact_nonzero"]), ["256"])
            self.assertEqual(row["parts"]["closed"][0], "0")
            self.assertEqual(row["parts"]["partial"], ["0", "0"])
            for phase, pair in row["parts"].items():
                self.assertEqual(
                    list(map(int, pair)),
                    [-int(x) for x in back["stages"][name]["parts"][phase]],
                )
        right["stages"]["reload"]["dot_numerator"] = "0"
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            interval_partition(values, masks, left, right)
        masks["partial"][0] = True
        with self.assertRaisesRegex(ValueError, "windows"):
            interval_partition(values, masks, left, right)
        values[1, 0, START - 1, 0] = 0.25
        with self.assertRaisesRegex(ValueError, "opening"):
            interval_partition(values, masks, left, right)

    def test_ordered_steps_require_exact_grid_boundaries(self):
        first = [i / GRID for i in range(1, GRID - 2)]
        widths = [0.25, 0.75, 0.75, 0.25, 0.75, 0.25]
        times = first + [(GRID - 3 + sum(widths[:i])) / GRID for i in range(1, 7)]
        self.assertEqual(
            repeated_tail(times, GRID),
            {"first_interval": GRID - 1, "widths_times_N": [0.75, 0.25]},
        )
        for invalid in (times[:-1], times[1:], times[:1] + times):
            with self.assertRaises(ValueError):
                repeated_tail(invalid, GRID)

    def test_only_strict_exceedances_after_first_full_contact_count(self):
        end = [i / GRID for i in range(1, GRID)]
        self.assertEqual(
            after_closure(end + [1.0], GRID, GRID - 1),
            {"steps": 1, "over_half_base": 1},
        )
        self.assertEqual(
            after_closure(end + [1 - 0.5 / GRID, 1.0], GRID, GRID - 1),
            {"steps": 2, "over_half_base": 0},
        )
        with self.assertRaisesRegex(ValueError, "missing"):
            after_closure(end[:-1] + [1.0], GRID, GRID - 1)
        with self.assertRaisesRegex(ValueError, "invalid accepted"):
            after_closure(end + [1.0], 2 * GRID, GRID - 1)

    def test_saved_intervals_recover_both_products_and_all_parts(self):
        report = read(OUT)
        for name, digest in report["source_sha256"].items():
            self.assertEqual(sha(HERE / name), digest)
        opened = report["end_open_points"]
        self.assertEqual(opened, [32] * 228 + [25, 21, 10, 8, 1] + [0] * 23)
        self.assertEqual(report["level_pairs"], [[256, 512], [512, 1024]])
        first = report["last_repeating_from"]
        self.assertEqual(first, 241)
        steps = report["accepted_profiles"]
        self.assertEqual(report["first_closed_endpoint"], 234)
        for key, wanted in {
            "baseline": [(79, 0), (92, 0), (176, 0)],
            "middle": [(61, 0), (90, 0), (89, 87)],
            "doubled": [(56, 0), (90, 0), (88, 88)],
        }.items():
            for n, expected in zip((256, 512, 1024), wanted, strict=True):
                row = steps[key][str(n)]["after_first_closed_endpoint"]
                self.assertEqual((row["steps"], row["over_half_base"]), expected)
        self.assertEqual(
            max(
                v["first_interval"]
                for levels in steps.values()
                for v in levels.values()
            ),
            first,
        )
        for label, levels in steps.items():
            for n, profile in levels.items():
                sizes = profile["widths_times_N"]
                self.assertEqual(
                    sum(Fraction(v) for v in sizes), Fraction(int(n), GRID)
                )
            fine = levels["1024"]["widths_times_N"]
            self.assertEqual(fine, [0.5] * 8 if label == "baseline" else [1.0] * 4)
        for label, carry in (
            ("middle", read(DIAGNOSIS)["carry"]),
            ("doubled", read(CARRY)),
        ):
            result = report["cases"][label]
            power = result["denominator_power_of_two"]
            self.assertEqual(tuple(result["stages"]), tuple(LATER))
            for stage, row in result["stages"].items():
                delta = int(row["after"]) - int(row["before"])
                self.assertEqual(
                    int(row["before"]), scaled_dot(carry["baseline"], stage, power)
                )
                self.assertEqual(
                    int(row["after"]), scaled_dot(carry["trial"], stage, power)
                )
                self.assertLess(int(row["after"]), 0)
                self.assertGreater(int(row["before"]), 0)
                parts = row["parts"]
                values = row["recontact_nonzero"]
                self.assertEqual({int(i) for i in values}, set(range(229, 257)))
                self.assertEqual(sum(sum(map(int, p)) for p in parts.values()), delta)
                for side in range(2):
                    for state, positions in zip(
                        PHASES,
                        (range(1, 229), range(229, 234), range(234, 257)),
                        strict=True,
                    ):
                        self.assertEqual(
                            int(parts[state][side]),
                            sum(
                                int(values.get(str(i), [0, 0])[side]) for i in positions
                            ),
                        )
                late = sum(
                    sum(map(int, v)) for i, v in values.items() if int(i) >= first
                )
                self.assertTrue(0.71 < Fraction(late, delta) < 0.76)
                self.assertTrue(
                    0.97 < Fraction(sum(map(int, parts["closed"])), delta) < 0.99
                )
