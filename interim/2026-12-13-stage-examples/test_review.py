import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import stage_review as review


class Review(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.job = Path(tmp.name)
        self.name = '=1+1,<script>alert("x")</script>'
        for folder in ("ground", "solver", "results"):
            (self.job / folder).mkdir()
        inputs = (
            "ground/ground.json",
            "ground/mesh.json",
            "stages.json",
            review.RESULT,
        )
        for key in (*inputs, review.SOLVER):
            self.write(key, {"name": key})
        solver = review.sha(self.job / review.SOLVER)
        records = {"X:\\old\\" + key: review.sha(self.job / key) for key in inputs}
        self.write(
            "accepted-stage-run.json",
            {
                "schema": "soil-fem-accepted-staged-run/1",
                "inputs_and_results_sha256": records,
                "solver_binary_sha256": solver,
            },
        )
        result = review.sha(self.job / review.RESULT)
        self.write(
            "results/export-verification.json",
            {
                "schema": "soil-fem-stage-export/2",
                "mesh_sha256": review.sha(self.job / inputs[1]),
                "result_sha256": result,
                "vtu_roundtrip": "passed",
                "integration_point_roundtrip": "passed",
                "frame_count": 1,
            },
        )
        for group, prefix in (
            ("stages", "stage"),
            ("integration-points", "integration-points"),
        ):
            file = prefix + "-000.vtu"
            self.write("results/" + file, "data")
            self.write(
                "results/" + group + ".pvd",
                f'<VTKFile><Collection><DataSet group="{review.escape(self.name)}" file="{file}" timestep="0"/></Collection></VTKFile>',
            )
        self.data = {
            "source": result,
            "solver": solver,
            "xyz": [[0, 0, 0]] * 4,
            "frames": [
                {
                    "name": self.name,
                    "total": [None, [3, 4, 0], [0, 0, -3], [3, 4, 0]],
                    "active": 1,
                }
            ],
        }
        self.payload(review.SECTION, self.data)
        self.diag = {
            "sha256": result,
            "status": "complete",
            "frameCount": 1,
            "resultSchema": "soil-fem-stage-result/4",
            "accepted": 1,
            "rejected": 2,
            "verification": 1,
        }
        self.payload(review.DIAGNOSTICS, self.diag)
        self.audit = {
            "schema": "soil-fem-stage-verification/2",
            "vtu_roundtrip": "passed",
            "frames": [{"stage": self.name, "independent_force_residual": 1e-11}],
        }
        self.write("stage-verification.json", self.audit)

    def write(self, key, obj):
        (self.job / key).write_text(
            obj if isinstance(obj, str) else json.dumps(obj), encoding="utf8"
        )

    def payload(self, key, obj):
        self.write(
            key,
            '<script type="application/json">'
            + json.dumps(obj).replace("<", r"\u003c")
            + "</script>",
        )

    def test_escaped_html_and_numeric_csv(self):
        self.assertEqual(review.assemble(self.job), 1)
        page = (self.job / review.INDEX).read_text(encoding="utf8")
        self.assertIn(review.escape(self.name), page)
        self.assertNotIn("<script>", page)
        csv = (self.job / review.TABLE).read_text()
        self.assertIn("0,1,3,5.0,1,-3,2,1e-11", csv)
        self.assertNotIn("=1+1", csv)
        with patch.object(review.subprocess, "run", side_effect=AssertionError):
            self.assertEqual(review.assemble(self.job, check=True), 1)
        with self.assertRaisesRegex(ValueError, "already exists"):
            review.assemble(self.job)

    def test_change_after_generation(self):
        review.assemble(self.job)
        for name in (
            "ground/ground.json",
            review.SOLVER,
            review.RESULT,
            review.INDEX,
            review.TABLE,
            "results/stage-000.vtu",
            review.SECTION,
            review.MANIFEST,
            "stage-verification.json",
        ):
            path = self.job / name
            raw = path.read_bytes()
            with self.subTest(filename=name), self.assertRaises(ValueError):
                path.write_bytes(raw + (b"x" if name == review.MANIFEST else b" "))
                review.assemble(self.job, check=True)
            path.write_bytes(raw)

    def legacy(self):
        filename = "results/export-verification.json"
        export = review.read(self.job / filename)
        export["schema"] = "soil-fem-stage-export/1"
        del export["integration_point_roundtrip"]
        self.write(filename, export)
        for name in ("integration-points.pvd", "integration-points-000.vtu"):
            (self.job / "results" / name).unlink()

    def test_original_k0_cell_only_export(self):
        self.legacy()
        self.payload(review.SECTION, {**self.data, "cells": [[0, 1, 2, 3]]})
        self.payload(
            review.DIAGNOSTICS, {**self.diag, "resultSchema": "soil-fem-stage-result/1"}
        )
        self.write(
            "stage-verification.json",
            {**self.audit, "schema": "soil-fem-stage-verification/1"},
        )
        self.assertEqual(review.assemble(self.job), 1)
        self.assertEqual(review.assemble(self.job, check=True), 1)

    def test_legacy_inventory_cannot_replace_high_order_export(self):
        self.legacy()
        with self.assertRaisesRegex(ValueError, "incompatible"):
            review.assemble(self.job)

    def test_missing_integration_point_check(self):
        filename = "results/export-verification.json"
        export = review.read(self.job / filename)
        del export["integration_point_roundtrip"]
        self.write(filename, export)
        with self.assertRaisesRegex(ValueError, "VTU verification"):
            review.assemble(self.job)

    def test_missing_vtu(self):
        (self.job / "results/stage-000.vtu").unlink()
        with self.assertRaisesRegex(ValueError, "collection"):
            review.assemble(self.job)
        self.assertFalse((self.job / review.INDEX).exists())

    def test_reordered_pvd(self):
        path = self.job / "results/stages.pvd"
        path.write_text(path.read_text().replace('timestep="0"', 'timestep="1"'))
        with self.assertRaisesRegex(ValueError, "collection"):
            review.assemble(self.job)

    def test_ambiguous_capture(self):
        self.write("mesh.json", {})
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            review.assemble(self.job)

    def test_incomplete(self):
        for changed in (
            {"status": "checkpoint"},
            {"frameCount": 2},
            {"sha256": "other"},
        ):
            self.payload(review.DIAGNOSTICS, {**self.diag, **changed})
            with self.assertRaisesRegex(ValueError, "unmatched"):
                review.assemble(self.job)

    def test_foreign_solver(self):
        self.payload(
            review.DIAGNOSTICS,
            {**self.diag, "resultSchema": "soil-fem-stage-result/13"},
        )
        for solver in (None, self.job / review.RESULT):
            with self.assertRaisesRegex(ValueError, "explicit matching"):
                review.assemble(self.job, solver=solver)

    def test_wrong_audit(self):
        for changed in (
            {"schema": "unknown"},
            {"vtu_roundtrip": "failed"},
            {"frames": []},
            {"frames": [{"stage": "wrong"}]},
        ):
            with self.assertRaises(ValueError):
                review.frame_summary(self.data, {**self.audit, **changed}, None)

    def test_weights(self):
        points = [{"weight": x} for x in (1, 3, 6, 11, 13)]
        values = [
            {"status": status, "pressure": p}
            for status, p in zip(
                ("open", "stick", "slip", "tied", "inactive"), (0, 1, 5, None, None)
            )
        ]
        result = review.joint_values(points, values)
        self.assertEqual(list(result.values()), [10, 10, 60, 3.3])
        self.assertEqual(
            list(review.joint_values(points[3:], values[3:]).values()),
            [0, None, None, None],
        )
        with self.assertRaises(ValueError):
            review.joint_values(points, values[:-1])
        for invalid in (-1, float("nan")):
            with self.assertRaises(ValueError):
                review.joint_values([{"weight": invalid}], values[:1])

    def test_invalid_field(self):
        for bad in ([[0, 0]] * 4, [None] * 4, [[float("inf"), 0, 0]] * 4):
            self.data["frames"][0]["total"] = bad
            with self.assertRaises(ValueError):
                review.frame_summary(self.data, self.audit, None)


if __name__ == "__main__":
    unittest.main()
