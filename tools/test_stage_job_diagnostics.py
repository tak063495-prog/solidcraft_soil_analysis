"""Exercise the real stage job CLI, progress log and inherited attempts."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import export_stage_diagnostics as diag

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
SOLVER = Path(
    os.environ.get(
        "SOIL_FEM_SOLVER",
        ROOT
        / "target/release"
        / ("soil-fem-3d.exe" if os.name == "nt" else "soil-fem-3d"),
    )
)


def decoded(path):
    left, right = diag.TEMPLATE.read_text(encoding="utf8").split("__ATTEMPTS__")
    html = path.read_text(encoding="utf8")
    if not html.startswith(left) or not html.endswith(right):
        raise ValueError("invalid HTML template")
    return json.loads(html[len(left) : -len(right)])


def invoke(*args, code=0):
    p = subprocess.run([SOLVER, *args], capture_output=True)
    if p.returncode != code:
        raise AssertionError((args, p.returncode, p.stdout, p.stderr))


class StageJobs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        base = Path(cls.tmp.name)
        mesh = EXAMPLES / "mc-column-mesh.json"
        ground = EXAMPLES / "ground-mc-column.json"
        case = EXAMPLES / "stages-mc-column.json"
        cls.paused = base / "stopped early"
        cls.resumed = base / "continued"
        cls.durable = base / "automatic"
        cls.failed = base / "Newton limit"
        invoke("prepare-stages-job", mesh, ground, case, cls.paused)
        invoke("stop-stages-job", cls.paused)
        invoke("run-stages-job", cls.paused, code=2)
        invoke("prepare-stages-resume", cls.paused, cls.resumed)
        invoke("run-stages-job", cls.resumed)
        invoke("prepare-durable-stages-job", mesh, ground, case, "2", cls.durable)
        invoke("run-stages-job", cls.durable)
        failed = json.loads(case.read_bytes())
        failed["settings"].update(maximum_newton_iterations=1, minimum_increment=0.5)
        failed["verification_reject_once_stages"] = []
        path = base / "case.json"
        path.write_text(json.dumps(failed), encoding="utf8")
        invoke("prepare-stages-job", mesh, ground, path, cls.failed)
        invoke("run-stages-job", cls.failed, code=1)

    def copy(self, job):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        copy = Path(tmp.name)
        for name in (
            "status.json",
            "job.json",
            "progress.jsonl",
            "result.json",
            "incomplete.json",
        ):
            if (job / name).exists():
                shutil.copyfile(job / name, copy / name)
        return copy

    def test_resume_only_adds_new_events(self):
        prefix = diag.job_data(self.paused)
        self.assertEqual(prefix["status"], "checkpoint")
        resumed = diag.job_data(self.resumed)
        self.assertEqual(
            resumed["job"]["inherited"], prefix["accepted"] + prefix["rejected"]
        )
        self.assertEqual(resumed["status"], "complete")
        trials = [r for phase in resumed["phases"] for r in phase["trials"]]
        self.assertEqual(["sweeps" in r for r in trials], [False] * 2 + [True] * 5)
        self.assertEqual(trials[0]["tag"], "verification")

    def test_durable_events_match_uninterrupted_increments(self):
        target = self.durable.parent / "auto.html"
        report = diag.export(self.durable, target)
        self.assertEqual(decoded(target), report)
        self.assertEqual(report["job"]["inherited"], 0)
        self.assertEqual(
            report["job"]["events"],
            sum(1 for _ in (self.durable / "progress.jsonl").read_bytes().splitlines()),
        )
        for phase in report["phases"]:
            for row in phase["trials"]:
                (steps,) = [s["steps"] for s in row["sweeps"]]
                self.assertEqual(row["force"], steps[-1]["force"])
                self.assertEqual(row["newton"], len(steps) - 1)
                self.assertEqual(
                    row["linear"]["count"], sum(len(x["solves"]) for x in steps)
                )

    def test_rejected_trial_distinguishes_recorded_and_log_solves(self):
        report = diag.job_data(self.failed)
        self.assertEqual(report["status"], "incomplete")
        trial = report["phases"][1]["trials"][0]
        self.assertEqual(trial["tag"], "newton")
        self.assertEqual(trial["linear"]["count"], 0)
        steps = trial["sweeps"][0]["steps"]
        self.assertEqual(len(steps), 2)
        self.assertEqual(len(steps[0]["solves"]), 1)
        self.assertGreater(
            steps[-1]["force"], report["settings"]["relative_force_tolerance"]
        )
        self.assertEqual(steps[-1]["force"], trial["force"])

    def test_bad_artifact_or_identity(self):
        p = self.copy(self.failed)
        for field, value in (
            ("artifact", "../incomplete.json"),
            ("artifact_sha256", "b" * 64),
            ("job_id", "a" * 64),
            ("state", "running"),
            ("progress_events", 0),
            ("last_progress", None),
        ):
            data = json.loads((self.failed / "status.json").read_bytes())
            data[field] = value
            (p / "status.json").write_text(json.dumps(data))
            with self.subTest(field=field), self.assertRaises(ValueError):
                diag.job_data(p)

    def test_incomplete_reordered_or_foreign_log(self):
        p = self.copy(self.failed)
        original = (p / "progress.jsonl").read_bytes()
        lines = original.splitlines(keepends=True)
        for raw in [
            original[:-1],
            b"".join(lines[1:]),
            lines[0] + original,
            original.replace(b'"sequence":2', b'"sequence":3', 1),
            original.replace(b'"job_id":', b'"job_id":null,"job_id":', 1),
        ]:
            self.assertNotEqual(original, raw)
            (p / "progress.jsonl").write_bytes(raw)
            with self.assertRaises(ValueError):
                diag.job_data(p)
        for i, field, value in [
            (0, "progress", 0),
            (1, "newton_iteration", 1),
            (2, "stage_index", 2),
            (3, "relative_force_residual", 0),
            (4, "reason", "wrong"),
        ]:
            records = list(map(json.loads, lines))
            records[i]["progress"][field] = value
            (p / "progress.jsonl").write_bytes(
                b"".join(json.dumps(r).encode() + b"\n" for r in records)
            )
            with self.subTest(i=i), self.assertRaises(ValueError):
                diag.job_data(p)

    def test_multiple_paths_are_not_combined(self):
        events = [
            json.loads(s)["progress"]
            for s in (self.failed / "progress.jsonl").read_bytes().splitlines()
        ]
        row = diag.job_data(self.failed)["phases"][1]["trials"][0]
        mid = [r | {"progress": row["target"] / 2} for r in events[1:-1]]
        paths = diag.job_trial(iter(mid + events[1:]), 1, events[0]["stage"], row)
        self.assertEqual([s["target"] for s in paths], [0.25, 0.5])
        self.assertEqual([len(s["steps"]) for s in paths], [2, 2])
        with self.assertRaises(ValueError):
            diag.job_trial(iter(events[-1:]), 1, events[0]["stage"], row)


if __name__ == "__main__":
    unittest.main()
