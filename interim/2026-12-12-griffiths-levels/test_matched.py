import copy
import csv
import io
import unittest

import numpy as np
from matched_audit import EVIDENCE, REFERENCE, events, measure
from matched_samples import export
from secant_path import read


class MatchedLoad(unittest.TestCase):
    def setUp(self):
        self.build = read(EVIDENCE / "build.json")
        self.events = events(EVIDENCE / "trial.jsonl")
        self.data = read(EVIDENCE / "summary.json")

    def test_replay(self):
        values = measure(self.build, self.events)
        self.assertEqual({k: self.data[k] for k in values}, values)
        self.assertEqual(values["trial"]["accepted"], 24)
        self.assertEqual(len(values["trial"]["attempts"]), 24)
        self.assertTrue(values["same_accepted_coordinates"])
        self.assertTrue(values["end"]["complete"])
        self.assertEqual(values["five_percent_verdict"], "indeterminate")
        self.assertLessEqual(values["end"]["physical"], 1e-8)
        compare = self.data["comparison"]
        self.assertEqual(compare["original_vs_secant"], read(REFERENCE)["fields"])
        counts = compare["original_secant_changes"]
        self.assertEqual(counts["count"], 342)
        self.assertEqual(counts["matched_agrees_with_original"], 330)
        self.assertEqual(counts["matched_agrees_with_secant"], 12)
        self.assertEqual(
            compare["original_vs_matched"]["last_return"]["mismatches"], 21
        )
        self.assertEqual(compare["secant_vs_matched"]["last_return"]["mismatches"], 339)
        self.assertEqual(
            values["work_after_common_accepted_only"],
            {
                "original": [20, 304, 207898],
                "secant": [5, 125, 86342],
                "matched": [20, 186, 117503],
            },
        )
        self.assertEqual(
            sum(v for k, v in counts.items() if k.startswith("matched_")), 342
        )

    def test_tampering(self):
        for change in ("geometry", "prefix", "force", "count", "progress"):
            rows = copy.deepcopy(self.events)
            if change == "geometry":
                rows[0]["checkpoint"] = "0" * 64
            elif change == "prefix":
                rows[2]["relative_force_residual"] *= 1.1
            elif change == "force":
                rows[-1]["physical"] = 2e-8
            elif change == "count":
                rows[-1]["accepted"] -= 1
            else:
                rows[-2]["progress"] -= 1 / 1024
            with self.subTest(change=change), self.assertRaises(ValueError):
                measure(self.build, rows)

    def test_depth_samples(self):
        self.assertFalse(self.data["diagnostic"]["independent_audit_passed"])
        self.assertTrue(self.data["diagnostic"]["sample_only"])
        self.assertEqual(self.data["diagnostic"]["sample_limit"], 0.05)
        errors = self.data["diagnostic"]["displacement_sample_relative_L2_per_depth"]
        self.assertTrue(all(value > 0.05 for value in errors.values()))
        self.assertAlmostEqual(max(errors.values()), 0.15589260574350058, places=13)
        raw, peaks = export()
        rows = list(csv.reader(io.StringIO(raw.decode())))
        self.assertEqual(len(rows), 1984)
        self.assertEqual(len(rows[0]), 18)
        v = np.asarray(rows[1:], float)
        np.testing.assert_array_equal(v[:, 0], np.tile(np.arange(1, 662), 3))
        np.testing.assert_array_equal(v[:, 3], np.repeat([0, 0.5, 1], 661))
        self.assertTrue(np.isfinite(v).all())
        np.testing.assert_array_equal(v[:, 8:10] - v[:, 6:8], v[:, 12:14])
        np.testing.assert_array_equal(v[:, 10:12] - v[:, 6:8], v[:, 14:16])
        np.testing.assert_array_equal(v[:, 8:10] - v[:, 10:12], v[:, 16:18])
        for i, key in enumerate(("b_minus_a", "c_minus_a", "b_minus_c")):
            diff = np.linalg.norm(v[:, 12 + 2 * i : 14 + 2 * i], axis=1)
            j = np.argmax(diff)
            self.assertEqual(
                peaks[key], {"node": v[j, 0], "depth_m": v[j, 3], "norm_m": diff[j]}
            )
