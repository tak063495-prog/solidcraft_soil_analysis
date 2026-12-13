"""Validate job imports with a short real column solve and disposable copies."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.import_stage_job import INPUTS, SOLVER, capture, digest, inspect


class ImportChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        base = tempfile.TemporaryDirectory()
        cls.addClassCleanup(base.cleanup)
        cls.source = Path(base.name) / "柱 small job"
        solver = (
            ROOT
            / "target/release"
            / ("soil-fem-3d.exe" if os.name == "nt" else "soil-fem-3d")
        )
        for args in [
            [
                "prepare-durable-stages-job",
                "examples/mc-column-mesh.json",
                "examples/ground-geostatic-mc-column.json",
                "examples/stages-geostatic-column.json",
                "2",
                cls.source,
            ],
            ["run-stages-job", cls.source],
        ]:
            subprocess.run([solver, *args], check=True, capture_output=True, cwd=ROOT)

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.job = Path(temp.name) / "job"
        self.copy = Path(temp.name) / "imported"
        shutil.copytree(self.source, self.job)
        for original, name in INPUTS.items():
            dest = self.copy / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(self.job / original, dest)

    def test_verifies_result_and_progress_and_never_overwrites(self):
        record = capture(self.job, self.copy)
        self.assertEqual(
            record["result_sha256"], digest(self.copy / "stage-results.json")
        )
        self.assertEqual(record["result_sha256"], digest(self.job / "result.json"))
        self.assertEqual(record["progress_sha256"], digest(self.job / "progress.jsonl"))
        self.assertEqual(record["inherited_attempts"], 0)
        with self.assertRaisesRegex(ValueError, "receipt exists"):
            capture(self.job, self.copy)

    def test_not_succeeded(self):
        path = self.job / "status.json"
        status = json.loads(path.read_bytes())
        for state in ("prepared", "running", "checkpointed", "failed"):
            status["state"] = state
            path.write_text(json.dumps(status), encoding="utf8")
            with self.assertRaisesRegex(ValueError, "successful"):
                capture(self.job, self.copy)
        self.assertFalse((self.copy / "stage-results.json").exists())

    def test_corrupted_result(self):
        with (self.job / "result.json").open("ab") as out:
            out.write(b" ")
        with self.assertRaises(ValueError):
            capture(self.job, self.copy)

    def test_spliced_progress(self):
        path = self.job / "progress.jsonl"
        rows = path.read_bytes().splitlines(keepends=True)
        path.write_bytes(b"".join(rows[1:]))
        with self.assertRaises(ValueError):
            capture(self.job, self.copy)

    def test_binary_mismatch(self):
        (self.copy / SOLVER).write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "SolverPath"):
            capture(self.job, self.copy)

    def test_changed_input_and_copy(self):
        for path, reason in [
            (self.copy / "stages.json", "copy"),
            (self.job / "inputs/ground.json", "input"),
        ]:
            with path.open("ab") as stream:
                stream.write(b" ")
            with self.assertRaisesRegex(ValueError, "changed " + reason):
                capture(self.job, self.copy)

    def test_output_must_be_separate(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            inspect(self.job, self.job / "report", self.job / SOLVER)

    def test_no_clobber(self):
        existing = self.copy / "stage-results.json"
        existing.write_bytes(b"saved")
        with self.assertRaises(FileExistsError):
            capture(self.job, self.copy)
        self.assertEqual(existing.read_bytes(), b"saved")
        self.assertFalse((self.copy / "job-source.json").exists())
