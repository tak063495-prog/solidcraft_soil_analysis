import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from assembly_inputs import verified
from batch import HERE, sha
from tight_grid import LEVELS, POINTS, PRIOR, TRIALS, part, reunite
from tight_physical import ASSEMBLY, GRID, differences, field


class TightGrid(unittest.TestCase):
    def test_prior_positions_and_error_retention(self):
        cases = [{"point": i} for i in range(1296)]
        previous = {(1407, i, 16): {"index": 99, "source": i} for i in POINTS}
        rows = [
            {"index": i, "source": q}
            for i, q in enumerate(p for p in range(1296) if p not in POINTS)
        ]
        joined = reunite(cases, previous, rows, 1407, 16)
        self.assertEqual(
            [(r["index"], r["source"]) for r in joined], [(i, i) for i in range(1296)]
        )
        with self.assertRaisesRegex(ValueError, "missing calls"):
            reunite(cases, previous, rows[:-1], 1407, 16)
        rows.reverse()
        with self.assertRaisesRegex(ValueError, "ordering"):
            reunite(cases, previous, rows, 1407, 16)

    def test_recorded_failure_survives_reload_and_tampering_is_detected(self):
        from study import payload
        from tight_grid import digest

        cases = [{"point": i, "count": 1} for i in range(1296)]
        previous = {(1407, i, 1): {"index": 0, "error": "prior"} for i in POINTS}
        raw = b"".join(
            (json.dumps({"event": "end", "index": i, "error": "stop"}) + "\n").encode()
            for i in range(1294)
        )

        def failed(exe, requests):
            self.assertEqual(len(requests), 1294)
            return raw, digest(payload(requests))

        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            fake = folder / "fake"
            fake.write_bytes(b"test")
            args = cases, previous, folder, sha(fake), 1407, 1
            with patch("tight_grid.run", side_effect=failed) as mock:
                rows, log = part(*args, fake)
                self.assertEqual(log["errors"][297], {"point": 297, "reason": "prior"})
                self.assertEqual(len(log["errors"]), 1296)
                with self.assertRaisesRegex(ValueError, "incomplete"):
                    field(rows)
                self.assertEqual(part(*args, fake), (rows, log))
                mock.assert_called_once()
            (folder / "1407-1.jsonl").write_bytes(raw.replace(b"stop", b"different", 1))
            with self.assertRaisesRegex(ValueError, "receipt"):
                part(*args, None)

    def test_relative_changes_use_the_same_factor_original(self):
        base = np.ones((3, 42))
        after = base.copy()
        after[2, :6] *= 0.5
        result = differences(base, after)
        self.assertEqual(
            result["stress"], {"changed_points": 1, "max_relative": 0.5, "point": 2}
        )
        self.assertIsNone(result["tangent"]["point"])
        with self.assertRaisesRegex(ValueError, "zero original"):
            differences(np.zeros_like(base), after)

    def test_full_grid_and_assembled_comparisons(self):
        raw = verified(HERE / "tight-grid.json", GRID)
        self.assertEqual(raw["prior"], PRIOR)
        self.assertEqual(raw["criterion"], 1e-14)
        self.assertEqual(
            [(r["trial"], r["factor"]) for r in raw["batches"]],
            [(t, f) for f in LEVELS for t in TRIALS],
        )
        self.assertEqual(sum(r["new_calls"] for r in raw["batches"]), 20704)
        for row in raw["batches"]:
            base_steps = 1311 if row["trial"] in (1407, 1408) else 1308
            self.assertEqual(
                row["total_substeps_requested"], base_steps * row["factor"]
            )
            self.assertEqual(row["included_prior"], list(POINTS))
            self.assertFalse(row["errors"])
        baseline = verified(HERE / "assembly.json", ASSEMBLY)
        report = json.loads((HERE / "tight-physical.json").read_bytes())
        self.assertEqual(report["grid"], GRID)
        self.assertEqual(report["original"], ASSEMBLY)
        self.assertEqual(list(report["trials"]), list(map(str, TRIALS)))
        for key, entry in report["trials"].items():
            old = baseline["trials"][key]
            variants = entry["modes"]
            self.assertEqual(
                variants["standard_256"]["relative_force"],
                old["reference_relative_force"],
            )
            for f in (1, 16, 128):
                detail = variants[f"strict_{f}"]
                self.assertEqual(
                    detail["force_diff_over_standard_diff"],
                    detail["force_diff_kn"] / old["modes"][str(f)]["force_diff_kn"],
                )
                self.assertEqual(detail["tangent"]["largest_points"][0]["point"], 251)
            fine = variants["strict_128"]
            self.assertTrue(0.00056 < fine["force_diff_over_standard_diff"] < 0.00060)
            self.assertTrue(0.98 < fine["tangent_diff_over_standard_diff"] < 0.982)
            self.assertEqual(fine["force"]["largest_points"][0]["point"], 1056)
            self.assertEqual(
                variants["standard_256"]["force"]["largest_points"][0]["point"], 297
            )


if __name__ == "__main__":
    unittest.main()
