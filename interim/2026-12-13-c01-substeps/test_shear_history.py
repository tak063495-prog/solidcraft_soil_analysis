import math
import unittest

import numpy as np
from shear_history import (
    GRID,
    KEYS,
    LEVELS,
    OUT,
    POINTS,
    compress,
    decomposition,
    read,
    switches,
)


class ShearHistory(unittest.TestCase):
    def test_carry_interaction_and_change(self):
        # The fine difference changes from 2 to -1, the coarse from 1 to 3.
        values = np.zeros((3, GRID + 1, 1))
        values[0, :, 0] = 1
        values[2, :, 0] = -2
        values[0, 11:, 0] = 3
        values[2, 11:, 0] = 1
        ref = {"coarse_norm": math.sqrt(10 + 246 * 9), "fine_norm": math.sqrt(40 + 246)}
        result = decomposition(values, ref, {"interval": (10, 12)})
        window = result["windows"]["interval"]
        self.assertEqual(window["carried"], 6)
        self.assertEqual(window["interaction"], -32)
        self.assertEqual(window["increments"], 10)
        self.assertEqual(window["observed"], -16)
        self.assertEqual(result["total"], 30 - 8 * 246)
        self.assertEqual(result["last_sign_from"], 14)
        self.assertEqual(result["peak_decrease"], 11)
        with self.assertRaisesRegex(ValueError, "reference gap"):
            decomposition(values, ref | {"coarse_norm": 1.0}, {})

    def test_switches_detect_different_or_reversing_paths(self):
        s = np.ones((3, GRID + 1, POINTS), dtype=np.uint8)
        s[:, 30:] = 2
        self.assertEqual(switches(s), [30] * POINTS)
        s[0, 30, 5] = 1
        with self.assertRaisesRegex(ValueError, "different contact"):
            switches(s)
        s[:, 30, 5] = 2
        s[:, 35, 2] = 1
        with self.assertRaisesRegex(ValueError, "stick-to-slip"):
            switches(s)

    def test_missing_intervals(self):
        with self.assertRaises(ValueError):
            compress([[1.0]] * (GRID - 1))
        self.assertEqual(
            compress([[1.0]] * 25 + [[0.5, 0.5]] * (GRID - 25)),
            [[25, [1.0]], [GRID, [0.5, 0.5]]],
        )

    def test_saved_runs_and_decomposition(self):
        data = read(OUT)
        expected = {
            "baseline": ([186, 186, 168], [179, 162, 272]),
            "floor": ([191, 190, 227], [136, 136, 272]),
            "weighted": ([184, 184, 213], [223, 170, 272]),
        }
        for mode, (signs, steps) in expected.items():
            case = data["cases"][mode]
            self.assertEqual(
                case["first_slip"], data["cases"]["baseline"]["first_slip"]
            )
            self.assertEqual(
                [min(case["first_slip"]), max(case["first_slip"])], [168, 188]
            )
            for n, count in zip(LEVELS, steps, strict=True):
                widths = case["widths_times_N"][str(n)]
                pos = 0
                series = []
                for end, pieces in widths["runs"]:
                    self.assertGreater(end, pos)
                    self.assertTrue(all(0 < x <= 1 for x in pieces))
                    self.assertEqual(math.fsum(pieces), n / GRID)
                    series.extend([len(pieces)] * (end - pos))
                    pos = end
                self.assertEqual(pos, GRID)
                self.assertEqual(widths["counts"]["sliding"], count)
                self.assertEqual(sum(series[188:]), count)
            for field, sign in zip(KEYS, signs, strict=True):
                metric = case["metrics"][field]
                self.assertEqual(metric["last_sign_from"], sign)
                self.assertEqual(
                    metric["total"],
                    metric["numerator"] / 2 ** metric["denominator_power"],
                )
                windows = metric["windows"]
                for w in windows.values():
                    self.assertTrue(
                        math.isclose(
                            w["observed"],
                            w["carried"] + w["interaction"] + w["increments"],
                            rel_tol=1e-12,
                            abs_tol=1e-33,
                        )
                    )
                self.assertTrue(
                    math.isclose(
                        metric["total"],
                        math.fsum(
                            windows[z]["observed"]
                            for z in ("sticking", "transition", "sliding")
                        ),
                        rel_tol=1e-12,
                    )
                )
