import math
import unittest

import numpy as np
from fixed_transfer import (
    HERE,
    LEVELS,
    MID,
    NINETY,
    NINETY_SHA,
    ROUTES,
    case,
    opening,
    read,
    same_prefix,
    sha,
    stage_verdict,
)
from void_difference import decimal_check, pairwise


class FixedTransfer(unittest.TestCase):
    def test_response_partitions_each_opening_separately(self):
        result = read(HERE / "opening-response.json")
        self.assertEqual(result["samples_per_stage"], 256)
        for name, file, first, counts in (
            ("80", MID, 231, [10, 19, 23, 31, 32]),
            ("90", NINETY, 233, [3, 10, 20, 24, 32]),
        ):
            study = result["reports"][name]
            self.assertEqual(study["reference_sha256"], sha(file))
            self.assertEqual(
                study["split"],
                {"first": first, "full": first + 4, "contact_counts": counts},
            )
            for key in ("first", "full"):
                self.assertEqual(
                    study["target_factor_at_sample"][key],
                    int(name) / 100 * (1 - study["split"][key] / 256),
                )
            original = read(file)["fields"]["reaction"]["by_stage"]["recontact"]
            self.assertEqual(
                {"points": 256, "meets": True, **study["metrics"]}, original
            )
            for key in ("coarse", "fine"):
                pieces = study["pairs"][key]["phase_kn2"]
                self.assertTrue(
                    math.isclose(
                        sum(pieces.values()),
                        original[key + "_norm"] ** 2,
                        rel_tol=1e-12,
                    )
                )

    def test_only_prescribed_factors_change(self):
        for n in LEVELS:
            for route, factors in zip(
                ROUTES, [(1.0, -0.1, 0.1), (1.0, -0.075, 0.06)], strict=True
            ):
                fixed = case(route, n)
                expected = opening(n)
                for i, factor in zip((1, 3, 4), factors, strict=True):
                    expected["stages"][i]["target_factor"] = factor
                self.assertEqual(fixed, expected)
        for path, n in (("other", 512), ("alternate", 255)):
            with self.assertRaises(ValueError):
                case(path, n)

    def test_held_out_result(self):
        held = read(NINETY)
        self.assertEqual(sha(NINETY), NINETY_SHA)
        self.assertEqual(held["baseline_sha256"], sha(MID))
        self.assertEqual(held["driver_sha256"], read(MID)["driver_sha256"])
        self.assertEqual(held["verdict"], stage_verdict(held))
        self.assertTrue(held["finite_three_level_gate"])
        self.assertEqual(held["verdict"]["passed"], 154)
        self.assertEqual(
            (held["meets_on_prefix"], held["common_coordinates"]), (22, 1792)
        )
        for n in LEVELS:
            same_prefix(held["comparisons"][str(n)], "open")
        volume = read(HERE / "volume-path-ninety.json")
        self.assertEqual(volume["source_sha256"], NINETY_SHA)
        for source in ("from_total_displacement", "from_reported_strain"):
            rows = [
                s[source] for path in volume["levels"].values() for s in path.values()
            ]
            self.assertEqual(sum(row["components"] for row in rows), 1741824)
            self.assertEqual(max(row["max_binary64_steps"] for row in rows), 1)

    def test_cancellation_against_decimal(self):
        a = np.array([[[0.1, 1e-19, -0.1, 3.0, 4.0, 5.0]]])
        b = np.zeros_like(a)
        e = np.full((1, 1), 0.7)
        self.assertEqual(a[0, 0, :3].sum(), 0)
        d = pairwise(a, b, 0.7)
        self.assertTrue(math.isclose(d.item(), 1.7e-19, rel_tol=1e-15))
        decimal_check([a, b], [e, e], [d], 0.7)
        with self.assertRaises(ValueError):
            decimal_check([a, b], [e, e], [np.zeros_like(d)], 0.7)
        with self.assertRaises(ValueError):
            pairwise(a, b[:, :, :3], 0.7)
        a[0, 0, 0] = math.nan
        with self.assertRaises(ValueError):
            pairwise(a, b, 0.7)

    def test_comparison_does_not_replace_original_metric(self):
        result = read(HERE / "void-difference.json")
        self.assertEqual(result["source_sha256"], [sha(MID), NINETY_SHA])
        self.assertEqual(result["components_per_level"], 82944)
        for path in (MID, NINETY):
            self.assertEqual(
                {"points": 256, **result["stored"]},
                read(path)["fields"]["void"]["by_stage"]["geostatic"],
            )
        self.assertLess(result["stored"]["cosine"], 0.09)
        self.assertGreater(result["unrounded_differences"]["cosine"], 0.997)
        self.assertEqual(len(result["decimal60"]), 3)
        for row in result["decimal60"]:
            self.assertLessEqual(row["max_ulps"], 1)
            self.assertLess(row.get("max_pair_error", 0), 3e-32)
