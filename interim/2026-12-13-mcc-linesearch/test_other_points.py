"""Frozen linkage and partition checks independent of the large probe output files."""

import json
import unittest

from batch import HERE, LEVELS
from doubling import CONTROL, LIMIT
from other_points import BINARY, TRIALS


class PredictorAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "other-points.json").read_bytes())

    def test_captured_batch_and_all_response_levels(self):
        archive = HERE.with_name("2026-12-13-nc-entry") / "evidence/capture.json"
        controls = json.loads(archive.read_bytes())["controls"]
        self.assertEqual(
            self.data["parents"],
            {
                str(r["trial"]): {
                    "parent": r["parent_sha256"],
                    "batch": r["batch_sha256"],
                }
                for r in controls
            },
        )
        levels = self.data["levels"]
        self.assertEqual(set(levels), set(map(str, (*LEVELS, *CONTROL))))
        for record in levels.values():
            self.assertEqual(record["binary"], BINARY)
            self.assertEqual(record["errors"], 0)

    def test_small_pressures_not_covered_by_original_repartition(self):
        ids = [f"{t}/{i}" for t in TRIALS for i in (29, 352, 378, 381)]
        self.assertEqual(self.data["below_binary64"], ids)
        self.assertTrue(set(ids).isdisjoint(self.data["repartitioned"]))
        for row, key in zip(self.data["small_pressure_cases"], ids, strict=True):
            self.assertEqual(row["id"], key)
            self.assertLess(row["exponent"], -1074)
            self.assertEqual(row["base_count"], 1)
            self.assertEqual(row["selected"], 32 if key.endswith("/378") else 16)
            self.assertGreater(max(row["differences"]["1"].values()), LIMIT)
            self.assertLessEqual(max(row["differences"]["16"].values()), LIMIT)

    def test_consecutive_selection_and_fixed_sixteen(self):
        all_points = self.data["groups"]["all"]
        self.assertEqual(all_points["count"], 5176)
        self.assertEqual(sum(all_points["selections"].values()), 5176)
        methods = all_points["methods"]
        self.assertEqual(methods["1"]["outside_target"], 194)
        self.assertEqual(methods["1"]["maximum"]["tangent"]["id"], "1407/378")
        self.assertEqual(methods["8"]["outside_target"], 8)
        for key in ("selected", "16", "128"):
            self.assertEqual(methods[key]["within_target"], 5176)
            self.assertEqual(methods[key]["missing"], 0)
        self.assertEqual(methods["selected"]["requested_substeps"], 17338)
        self.assertEqual(methods["16"]["requested_substeps"], 83680)


if __name__ == "__main__":
    unittest.main()
