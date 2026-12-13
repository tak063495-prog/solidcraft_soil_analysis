import copy
import math
import unittest

import numpy as np
from boundary_report import SOURCE, work_details
from closing_refinement import changed, refined
from loading_work import (
    GRID,
    HERE,
    KEYS,
    LEVELS,
    LOADING,
    PAIRED,
    read,
    same_prefix,
    sha,
    split_change,
)


class ShearTransfer(unittest.TestCase):
    def test_next_reclosure_study_keeps_the_opening_from_d(self):
        for n in LEVELS:
            baseline = changed(n)
            probe = refined(n)
            original = baseline["settings"]["boundary_refinements"]["recontact"]
            self.assertEqual(original, {"minimum_contact_substeps": n // 16})
            original["minimum_contact_substeps"] *= 2
            self.assertEqual(original, {"minimum_contact_substeps": n // 8})
            self.assertEqual(probe, baseline)

    def test_shear_and_opening_can_cancel_completely(self):
        values = np.zeros((3, GRID + 1, 32))
        values[1:, 0, 5] = 2.0
        r = split_change(values)
        self.assertEqual(r["coarse"]["cosine"], -1.0)
        self.assertEqual(r["coarse"]["entry_norm"], 32)
        self.assertEqual(r["coarse"]["increment_norm"], 32)
        self.assertEqual(r["coarse"]["whole_norm"], 0)
        self.assertIsNone(r["fine"]["cosine"])
        values[1, 12, 0] = np.nan
        with self.assertRaises(ValueError):
            split_change(values)
        with self.assertRaises(ValueError):
            split_change(values[:, 1:])

    def test_loading_matches_control_before_shear(self):
        record = read(LOADING)
        self.assertEqual(record["baseline_sha256"], sha(PAIRED))
        self.assertEqual(record["driver_sha256"], read(PAIRED)["driver_sha256"])
        self.assertEqual(record["common_coordinates"], 1792)
        self.assertTrue(record["verdict"]["complete"])
        for n in LEVELS:
            same_prefix(record["comparisons"][str(n)], "shear")
            for stage in record["levels"][str(n)]["stages"]:
                self.assertLessEqual(stage["attempts"], 1787)
                self.assertEqual(stage["last_accepted"], 1)

    def test_splits_reconstruct_both_opening_records(self):
        record = read(HERE / "loading-work.json")
        self.assertEqual(record["opening"]["source_sha256"], sha(LOADING))
        self.assertEqual(
            record["subsequent_dissipation"]["source_sha256"], sha(LOADING)
        )
        self.assertEqual(record["opening"]["fully_open_count"], 243)
        for name, case in (("paired", PAIRED), ("loading", LOADING)):
            d = read(case)
            for key in KEYS:
                s = record[name + "_split"][key]
                for prefix in ("coarse", "fine"):
                    r = s[prefix]
                    self.assertEqual(
                        int(r["entry_squared"])
                        + int(r["increment_squared"])
                        + 2 * int(r["entry_increment_dot"]),
                        int(r["whole_squared"]),
                    )
                    self.assertTrue(
                        math.isclose(
                            r["whole_norm"],
                            d["fields"][key]["by_stage"]["open"][prefix + "_norm"],
                            rel_tol=1e-12,
                        )
                    )
        paired = record["paired_split"]["endpoint_work"]
        self.assertGreater(
            paired["coarse"]["increment_norm"], paired["fine"]["increment_norm"]
        )
        self.assertLess(paired["coarse"]["whole_norm"], paired["fine"]["whole_norm"])
        self.assertLess(paired["coarse"]["cosine"], -0.98)

    def test_corrupt_decomposition_is_not_published(self):
        data = read(HERE / "loading-work.json")
        raw = [read(path) for path in SOURCE]
        self.assertEqual(set(work_details(data, raw)), {"10", "11", "12", "13"})
        broken = copy.deepcopy(data)
        broken["loading_split"]["plastic_dissipation"]["fine"][
            "entry_increment_dot"
        ] = "0"
        with self.assertRaisesRegex(ValueError, "inconsistent shear work"):
            work_details(broken, raw)
        data["paired_split"]["endpoint_work"]["coarse"]["whole_norm"] = 0.0
        with self.assertRaisesRegex(ValueError, "inconsistent work norms"):
            work_details(data, raw)
