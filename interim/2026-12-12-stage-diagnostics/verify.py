"""Check the saved failed slope and reproduce actual accepted, rejected and paused paths."""

import copy
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import export_stage_diagnostics as diag

SOLVER = Path(
    os.environ.get(
        "SOIL_FEM_SOLVER",
        ROOT
        / "target/release"
        / ("soil-fem-3d.exe" if os.name == "nt" else "soil-fem-3d"),
    )
)
EXAMPLES = ROOT / "examples"


def decoded(html):
    text = html.read_text(encoding="utf8")
    left, right = diag.TEMPLATE.read_text(encoding="utf8").split("__ATTEMPTS__")
    if not text.startswith(left) or not text.endswith(right):
        raise ValueError("wrong template")
    return json.loads(text[len(left) : -len(right)])


class Diagnostics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.folder = Path(cls.tmp.name)
        inputs = [
            EXAMPLES / (name + ".json")
            for name in ["mc-column-mesh", "ground-mc-column", "stages-mc-column"]
        ]
        cls.result = cls.folder / "run.json"
        cls.paused = cls.folder / "checkpoint.json"
        cls.resumed = cls.folder / "resumed.json"
        for command, tail in [
            ("solve-stages", [cls.result]),
            ("checkpoint-stages", ["1", cls.paused]),
            ("resume-stages", [cls.paused, cls.resumed]),
        ]:
            subprocess.run([SOLVER, command, *inputs, *tail], check=True)
        with cls.result.open("rb") as f:
            cls.selected, cls.digest = diag.read(f)

    def test_stream_selects_only_diagnostics(self):
        self.assertEqual(
            self.digest, hashlib.sha256(self.result.read_bytes()).hexdigest()
        )
        self.assertNotIn("last_committed", self.selected)
        for f in self.selected["frames"]:
            self.assertEqual(set(f), {"name", "relative_force_residual"})
        self.assertNotIn("materials", self.selected["ground"])
        data = diag.summarize(self.selected)
        self.assertEqual(
            (data["status"], data["accepted"], data["rejected"], data["verification"]),
            ("complete", 6, 1, 1),
        )
        self.assertIsNone(data["phases"][0]["progress"])
        self.assertEqual(data["phases"][1]["trials"][0]["tag"], "verification")
        self.assertEqual(data["phases"][1]["trials"][0]["committed"], 0)
        self.assertFalse(data["mechanicsVerified"])

    def test_pause_and_resume(self):
        report = self.folder / "paused.html"
        pause = diag.export(self.paused, report)
        self.assertEqual(pause, decoded(report))
        self.assertTrue(pause["checkpointChecksumChecked"])
        self.assertEqual(pause["status"], "checkpoint")
        self.assertEqual(pause["accepted"], 1)
        self.assertEqual(pause["stoppedPhase"], 1)
        self.assertFalse(pause["phases"][1]["finished"])
        self.assertEqual(pause["phases"][1]["progress"], 0.25)
        resumed = diag.export(self.resumed, self.folder / "resumed-info.json")
        self.assertEqual(diag.summarize(self.selected)["phases"], resumed["phases"])
        self.assertEqual(
            resumed["phases"][1]["trials"][:2], pause["phases"][1]["trials"]
        )

    def test_native_checksum_covers_omitted_material_state(self):
        raw = self.paused.read_bytes()
        pos = raw.index(b'"void_ratio":')
        changed = raw[:pos] + raw[pos:].replace(b'"void_ratio":', b'"other_ratio":', 1)
        self.assertNotEqual(raw, changed)
        tmp = self.folder / "corrupt.json"
        tmp.write_bytes(changed)
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            diag.export(tmp, self.folder / "refuse.html")
        self.assertFalse((self.folder / "refuse.html").exists())

    def test_checkpoint_identity_and_progress(self):
        item = json.loads(self.paused.read_bytes())
        for key in ("case_sha256", "solver_binary_sha256"):
            changed = copy.deepcopy(item)
            changed["identity"][key] = "0" * 64
            with self.assertRaisesRegex(ValueError, "identity"):
                diag.checkpoint_payload(None, changed)
        run = item["run"]
        run["continuation"]["progress"] = 0.5
        with self.assertRaisesRegex(ValueError, "continuation progress"):
            diag.summarize(run)

    def test_saved_xy2_all_steps_and_stop(self):
        expected = json.loads(
            (HERE.parent / "2026-12-12-griffiths-levels/xy2-cutback.json").read_bytes()
        )
        data = decoded(ROOT / "docs/stage-cutback.html")
        self.assertEqual(data["sha256"], expected["files_sha256"]["result.json"])
        self.assertEqual(data["status"], "incomplete")
        self.assertEqual(data["frameCount"], 0)
        self.assertEqual(data["failure"], expected["failure_reason"])
        self.assertEqual(data["stoppedPhase"], 0)
        self.assertFalse(data["phases"][1]["trials"])
        self.assertFalse(data["phases"][0]["finished"])
        self.assertEqual(data["phases"][0]["progress"], expected["progress"])
        self.assertEqual(data["phases"][0]["reasons"], {"gmres": 5, "newton": 3})
        rows = data["phases"][0]["trials"]
        for row, old in zip(rows, expected["attempts"], strict=True):
            self.assertEqual(row["reason"], old["reason"])
            self.assertEqual(row["start"], old["progress_from"])
            self.assertEqual(row["target"], old["progress_to"])
            self.assertEqual(
                row["committed"], row["target"] if old["accepted"] else row["start"]
            )
            if row["tag"] == "gmres":
                self.assertIsNone(row["force"])
                self.assertIsNone(row["linear"]["iterations"])
                self.assertEqual(row["linear"]["failedIterations"], 3000)
                self.assertEqual(
                    row["linear"]["failedResidual"], float(old["reason"].split("=")[-1])
                )
            elif row["tag"] == "newton":
                self.assertTrue(row["fromMessage"])
                self.assertIsNone(row["newton"])
                self.assertEqual(row["force"], float(old["reason"].split("=")[-1]))
            else:
                self.assertEqual(row["force"], old["relative_force_residual"])

    def test_reject_impossible_history(self):
        for key in [
            "decisions",
            "continuity",
            "frame",
            "count",
            "rejection",
            "reason",
            "name",
            "unbound",
            "nan",
            "negative",
            "integer",
            "complete",
        ]:
            run = copy.deepcopy(self.selected)
            a = run["attempts"][0]
            if key == "decisions":
                a["accepted"] = True
            elif key == "continuity":
                run["attempts"][1]["progress_from"] = a["progress_to"]
            elif key == "frame":
                run["frames"][-1]["name"] = "other"
            elif key == "count":
                run["attempts"].pop()
            elif key == "rejection":
                a["committed_state_unchanged_on_rejection"] = False
            elif key == "reason":
                run["failure_reason"] = "failed"
            elif key == "name":
                a["stage"] = "wrong"
            elif key == "unbound":
                run["provenance"]["case_sha256"] = "0" * 63
            elif key == "nan":
                a["relative_force_residual"] = float("nan")
            elif key == "negative":
                a["newton_iterations"] = -1
            elif key == "integer":
                a["accepted"] = 0
            elif key == "complete":
                run["complete"] = False
            with self.subTest(key=key), self.assertRaises(ValueError):
                diag.summarize(run)

    def test_path_ratios_and_switches(self):
        path = dict(
            maximum_slip_error_m=2e-8,
            slip_budget_m=1e-8,
            maximum_dissipation_error_kpa_m=5e-8,
            dissipation_budget_kpa_m=1e-7,
            hidden_midpoint_switch_points=2,
            endpoint_disagreement_points=4,
        )
        a = copy.deepcopy(self.selected["attempts"][0])
        a.update(reason="joint_global_path_error_cutback", joint_path_error=path)
        result = diag.attempt(a, 0)
        self.assertEqual(result["tag"], "path")
        self.assertEqual(
            result["path"],
            {"slip": 2.0, "dissipation": 0.5, "hidden": 2, "disagree": 4},
        )
        path["slip_budget_m"] = 0.0
        with self.assertRaises(ValueError):
            diag.attempt(a, 0)

    def test_duplicate_truncated_and_dotted_fields(self):
        for b in (
            b'{"complete":true,"complete":false}',
            b'{"frames":[{"name":"A","name":"B"}]}',
            b'{"last_committed": {"test": [0,1',
            b"",
        ):
            with self.assertRaises((ValueError, diag.ijson.JSONError)):
                diag.read(io.BytesIO(b))
        raw = b'{"frames.item.name":"other","frames":[{"name":"valid","state":{"name":"other"}}]}'
        self.assertEqual(diag.read(io.BytesIO(raw))[0], {"frames": [{"name": "valid"}]})

    def test_script_neutral_and_exclusive_output(self):
        p = self.folder / "injection.json"
        output = self.folder / "history.html"
        run = json.loads(self.result.read_bytes())
        label = "</script><b>test</b>&"
        run["attempts"][0]["reason"] = label
        p.write_text(json.dumps(run))
        diag.export(p, output)
        self.assertEqual(decoded(output)["phases"][1]["trials"][0]["reason"], label)
        text = output.read_text(encoding="utf8")
        self.assertNotIn(label, text)
        self.assertNotIn("innerHTML", text)
        with self.assertRaises(FileExistsError):
            diag.export(p, output)
        self.assertEqual(text, output.read_text(encoding="utf8"))


if __name__ == "__main__":
    unittest.main()
