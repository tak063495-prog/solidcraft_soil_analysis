"""Keep the failed full-opening candidate and its 32-contact signs reproducible."""

import copy
import math
import unittest

from point_view import PAGE, build, series
from recontact_mid import OUT, SOURCE, read, validate


class MidTests(unittest.TestCase):
    def test_all_three_levels_share_the_prefix(self):
        report = read(SOURCE)
        trial = report["recontact_75_mid"]
        for n in ("256", "512", "1024"):
            row = report["comparison"][n]
            self.assertTrue(trial["levels"][n]["within_cap"])
            self.assertEqual(row["common_prefix"], 768)
            self.assertEqual(
                row["first_difference"], {"stage": "recontact", "sample": 229}
            )
            self.assertFalse(any(row["category_mismatches"].values()))
        self.assertEqual(PAGE.read_bytes(), build(True))
        self.assertEqual([v["passes"] for v in series(True)], [154, 151, 151])

    def test_stage_and_reductions_are_separate(self):
        data = read(OUT)
        validate(data)
        w = data["windows"]
        self.assertEqual(w["trial"]["common"], 22)
        self.assertEqual(w["trial"]["peak"], 1528)
        self.assertEqual(w["smaller"], 5)
        self.assertFalse(w["candidate"])
        self.assertEqual(w["contact"]["different_from_reference"], [[0] * 3] * 2)
        for metric, windows in w["comparison"].items():
            for window, pairs in windows.items():
                for key in ("coarse", "fine"):
                    smaller = metric == "reaction" or (
                        window == "common" and key == "fine"
                    )
                    self.assertIs(pairs[key]["smaller"], smaller)
                    if window == "recontact":
                        terms = w["by_contact"][metric][key]
                        self.assertAlmostEqual(
                            math.fsum(
                                item["relative_contribution"]
                                for item in terms["groups"].values()
                            ),
                            (1 + pairs[key]["change"]) ** 2 - 1,
                            places=12,
                        )

    def test_carry_is_negative_even_before_cross_terms(self):
        data = read(OUT)
        for stage, count, samples in (
            ("reverse", 32, 7441),
            ("reload", 23, 4033),
            ("return", 32, 7718),
        ):
            row = data["points"]["stages"][stage]
            self.assertEqual(sum(int(x) < 0 for x in row["total"]), count)
            self.assertEqual(sum(row["negative_samples"]), samples)
            entry = data["carry"]["trial"]["stages"][stage]
            self.assertLess(int(entry["terms"]["carried"]), 0)
            self.assertLess(int(entry["terms"]["mixed"]), 0)
            self.assertGreater(int(entry["terms"]["added"]), 0)
            self.assertFalse(entry["cumulative"]["meets"])
            self.assertGreater(entry["since_end_of_recontact"]["cosine"], 0)

    def test_reject_changed_scores_and_masks(self):
        data = read(OUT)
        for key, val, reason in (
            ("candidate", True, "verdict"),
            ("smaller", 8, "reductions"),
        ):
            changed = copy.deepcopy(data)
            changed["windows"][key] = val
            with self.assertRaisesRegex(ValueError, reason):
                validate(changed)
        changed = copy.deepcopy(data)
        changed["windows"]["contact"]["open_points"][0] = 0
        with self.assertRaisesRegex(ValueError, "mask"):
            validate(changed)
        data["carry"]["trial"]["stages"]["reverse"]["cumulative"]["meets"] = True
        with self.assertRaisesRegex(ValueError, "cumulative metric"):
            validate(data)
