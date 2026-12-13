import math
import unittest

import numpy as np
from fixed_reclosure import HERE, LEVELS, SOURCES, read, sha
from reclosure_windows import GRID, KEYS, breakdown, windows


class AcceptedWindows(unittest.TestCase):
    def test_interior_targets_stay_in_their_window(self):
        self.assertEqual(
            windows([0.125, 0.25, 0.5, 0.75, 1], 4),
            [(0.125, 0.25), (0.5,), (0.75,), (1,)],
        )

    def test_missing_repeated_out_of_order_or_extra(self):
        for path in (
            [0.25, 1],
            [0.5, 0.5, 1],
            [0.3, 0.2, 0.5, 1],
            [0.5, 1, 1.1],
            [math.nextafter(0.5, 1), 1],
        ):
            with self.subTest(path=path), self.assertRaises(ValueError):
                windows(path, 2)

    def test_initial_offset_and_invalid_mask_are_rejected(self):
        with self.assertRaises(ValueError):
            breakdown(np.array([1, 1], dtype=object), 1, np.array([True]))
        with self.assertRaises(ValueError):
            breakdown(np.array([0, 1], dtype=object), 1, np.array([0]))

    def test_carry_and_cancellation(self):
        result = breakdown(
            np.array([[0], [3], [2], [1]], dtype=object),
            2,
            np.array([True, False, False]),
        )
        self.assertEqual(result["changed_windows_squared"], "27")
        self.assertEqual(result["same_windows_squared"], "5")
        self.assertEqual(result["dot"], "-9")
        self.assertEqual(result["total_squared"], "14")
        self.assertEqual(result["total_norm"], math.sqrt(14) / 2)
        self.assertEqual(result["first_nonzero"], 1)

    def test_retained_sums_and_comparison_norms(self):
        summary = read(HERE / "reclosure-windows.json")
        self.assertEqual(
            summary["sources_sha256"], {k: sha(path) for k, path in SOURCES.items()}
        )
        self.assertEqual(set(summary["levels"]), set(map(str, LEVELS)))
        for n, level in summary["levels"].items():
            for pair, metric in (("C_to_D", "coarse_norm"), ("D_to_G", "fine_norm")):
                source = level["pairs"][pair]
                indices = source["changed_windows"]
                self.assertEqual(sorted(set(indices)), indices)
                self.assertEqual(len(indices) + source["same_windows"], GRID)
                self.assertEqual(set(source["fields"]), set(KEYS))
                for key, data in source["fields"].items():
                    with self.subTest(n=n, pair=pair, field=key):
                        total = int(data["total_squared"])
                        self.assertEqual(
                            total,
                            int(data["same_windows_squared"])
                            + int(data["changed_windows_squared"])
                            + 2 * int(data["dot"]),
                        )
                        self.assertEqual(
                            data["total_norm"],
                            math.sqrt(total / (1 << data["denominator_power_of_two"])),
                        )
                        self.assertTrue(
                            math.isclose(
                                data["total_norm"],
                                level["local_floor_changes"][key][metric],
                                rel_tol=1e-12,
                            )
                        )
        fine = summary["levels"]["1024"]
        self.assertEqual(
            fine["pairs"]["D_to_G"]["changed_windows"], list(range(231, 236))
        )
        self.assertLess(fine["local_floor_changes"]["reaction"]["cosine"], 0)
