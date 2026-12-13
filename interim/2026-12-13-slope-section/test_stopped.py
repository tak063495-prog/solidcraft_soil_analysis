"""Export only the accepted state immediately before a failed geostatic trial."""

import copy
import shutil
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import slope_combine
import slope_csv
import slope_points
import slope_section as sec
import test_section as fixture


class Stopped(unittest.TestCase):
    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.f = f
        self.saved = f.root / "retained"
        sections = sec.Sections(f.mesh)
        sections.add(f.job, *sec.read_snapshot(f.b, f.job))
        sec.write_view(self.saved, sections.data())
        shutil.copytree(f.b, self.saved / "generation-2")
        self.sections = sections
        run = copy.deepcopy(f.runs[1])
        geo = run["geostatic"]
        geo["progress"] = geo["last_committed"]["stage_progress"] = 0.75
        geo["last_committed"]["material_states"][3]["equivalent_plastic_strain"] = 0.005
        reject = fixture.trial(4, False)
        reject["relative_force_residual"] = None
        geo["attempts"].extend(
            [fixture.trial(3), reject, dict(reject, progress_to=0.875)]
        )
        run["failure_reason"] = geo["failure_reason"] = (
            "geostatic cutback exhausted: test"
        )
        self.run_data = run
        self.record = {
            "generation": "stopped",
            "accepted": 3,
            "result_sha256": "1" * 64,
            "progress_sha256": "2" * 64,
        }

    def test_last_accepted_with_two_trailing_rejections(self):
        f = self.f
        with patch.object(
            slope_combine, "read_failed", return_value=(self.record, self.run_data)
        ):
            slope_combine.export(
                f.mesh, [self.saved], f.out, failed_job=f.root / "job", peaks=True
            )
        data = slope_csv.load(f.out)
        s = data["frames"][-1]["summary"]
        self.assertEqual(data["info"]["schema"], "soil-fem-slope-snapshot/3")
        self.assertEqual(
            [
                s[k]
                for k in (
                    "progress",
                    "accepted",
                    "rejected",
                    "failed_target",
                    "residual",
                )
            ],
            [0.75, 3, 3, 0.875, 1e-10],
        )
        self.assertEqual(s["peak"]["value"], 0.005)
        self.assertNotIn("physical_residual", s)
        self.assertEqual(list(slope_csv.rows(data, ids=[0]))[-1][0], "stopped")
        with self.assertRaisesRegex(ValueError, "--failed-job"):
            list(slope_points.samples(f.mesh, f.out))
        with patch.object(
            slope_points, "read_failed", return_value=(self.record, self.run_data)
        ):
            slope_points.export(
                f.mesh,
                f.out,
                f.out / "peaks.csv",
                sources=[self.saved],
                failed_job=f.root / "job",
                check=True,
            )
        s["failed_target"] = s["progress"]
        bad = f.root / "bad"
        sec.write_view(bad, data)
        with self.assertRaisesRegex(ValueError, "invalid stopped"):
            slope_csv.load(bad)

    def test_secant_origin_precedes_last_acceptance(self):
        run = self.run_data
        run["case"]["settings"]["geostatic_secant"] = True
        geo = run["geostatic"]
        geo["secant_previous"] = {
            "progress": 0.5,
            "displacement_m": geo["seed"]["displacement_m"],
        }
        self.assertEqual(len(sec.checked_history(run, 3, [], stopped=True)), 6)
        geo["secant_previous"]["progress"] = 0.75
        with self.assertRaisesRegex(ValueError, "previous"):
            sec.checked_history(run, 3, [], stopped=True)

    def test_no_advance_and_broken_rollback(self):
        run = self.run_data
        geo = run["geostatic"]
        geo["attempts"][-1]["committed_state_unchanged_on_rejection"] = False
        with self.assertRaisesRegex(ValueError, "changed on rejection"):
            self.sections.add(self.f.job, self.record, run)
        geo["attempts"][3:] = [fixture.trial(3, False)]
        geo["progress"] = geo["last_committed"]["stage_progress"] = 0.5
        with self.assertRaisesRegex(ValueError, "--through"):
            self.sections.add(self.f.job, dict(self.record, accepted=2), run)

    def test_job_status_and_source_integrity(self):
        f = self.f
        sha = fixture.save(f.root / "incomplete.json", self.run_data)
        trace = fixture.save(f.root / "progress.jsonl", {})
        status = {
            "job_id": f.job["job_id"],
            "state": "failed",
            "artifact": "incomplete.json",
            "artifact_sha256": sha,
            "reason": self.run_data["failure_reason"],
            "last_progress": {"kind": "rejected", "progress": 0.875},
        }
        evidence = {
            "job": {"id": f.job["job_id"], "inherited": 0, "sha256": trace},
            "phases": [
                {
                    "kind": "geostatic",
                    "finished": False,
                    "progress": 0.75,
                    "accepted": 3,
                    "trials": [{"target": 0.875}],
                }
            ],
            "sha256": sha,
            "status": "incomplete",
            "failure": status["reason"],
        }
        with (
            patch.object(sec, "job_header", return_value=(f.job["binding"], status)),
            patch.object(sec, "job_data", return_value=evidence),
        ):
            rec, run = sec.read_failed(f.root, f.job)
            self.assertEqual(rec["generation"], "stopped")
            self.assertEqual(run, self.run_data)
            fixture.save(f.root / "progress.jsonl", {"tampered": True})
            with self.assertRaisesRegex(ValueError, "changed final job"):
                sec.read_failed(f.root, f.job)
            status["state"] = "running"
            with self.assertRaisesRegex(ValueError, "failed job"):
                sec.read_failed(f.root, f.job)

    def test_retained_result(self):
        data = slope_csv.load(fixture.HERE / "r180-stop")
        self.assertEqual(len(data["frames"]), 12)
        last = data["frames"][-1]["summary"]
        self.assertEqual(last["progress"], 4017 / 4096)
        self.assertEqual(last["failed_target"], 4018 / 4096)
        self.assertEqual(last["accepted"], 182)
        self.assertEqual(last["rejected"], 8)
        self.assertLess(last["residual"], 1e-8)
        self.assertIn("GMRES iteration limit 3000", last["failure_reason"])
