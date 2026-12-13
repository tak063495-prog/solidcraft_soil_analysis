"""Exercise a rotating two-slot recovery job with the real progress reader."""

import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import slope_milestones as ms
import test_section as fixture


class Milestones(unittest.TestCase):
    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.f = f
        self.live = f.a
        self.out = f.out
        inp = self.live / "inputs"
        inp.mkdir()
        (inp / "mesh.json").write_bytes(f.mesh.read_bytes())
        binding = f.job["binding"]
        hashes = binding["files_sha256"]
        hashes["inputs/ground.json"] = fixture.save(
            inp / "ground.json",
            {"initialization": {"relative_equilibrium_tolerance": 1e-9}},
        )
        hashes["inputs/case.json"] = fixture.save(
            inp / "case.json",
            {
                "settings": {
                    "relative_force_tolerance": 1e-8,
                    "maximum_newton_iterations": 35,
                    "minimum_increment": 1 / 4096,
                }
            },
        )
        f.job["job_id"] = ms.section.sha(ms.section.compact(binding).encode())
        fixture.save(self.live / "job.json", f.job)
        self.publish(1)

    def publish(self, generation, *, state="running", extra=False, wrong_force=False):
        f = self.f
        run = f.runs[generation - 1]
        events = []

        def append(kind, **info):
            events.append(
                {
                    "schema": "soil-fem-stages-job-progress/1",
                    "job_id": f.job["job_id"],
                    "sequence": len(events) + 1,
                    "progress": {
                        "schema": "soil-fem-stage-progress/1",
                        "kind": kind,
                        "stage_index": 0,
                        "stage": "geostatic_equilibration",
                        "progress": target,
                        **info,
                    },
                }
            )

        for a in run["geostatic"]["attempts"]:
            target = a["progress_to"]
            a["reason"] = (
                ms.progress.diag.OK if a["accepted"] else "Newton iteration limit"
            )
            append("attempt_started")
            if a["accepted"]:
                for i in range(2):
                    append(
                        "newton",
                        newton_iteration=i,
                        relative_force_residual=0.1,
                        maximum_material_partitions=1,
                    )
                    append(
                        "linear_solved",
                        newton_iteration=i,
                        reason=None,
                        linear_solve={
                            "method": "dense_lu",
                            "iterations": 8,
                            "true_relative_residual": 1e-11,
                            "elapsed_seconds": 0.1,
                        },
                    )
            append(
                "accepted" if a["accepted"] else "rejected",
                reason=a["reason"],
                relative_force_residual=3e-10
                if wrong_force
                else a["relative_force_residual"],
                newton_iteration=a["newton_iterations"],
            )
        if extra:
            target = 0.88
            append("attempt_started")
        f.write_slot(self.live, run, generation)
        (self.live / "progress.jsonl").write_bytes(
            b"".join(ms.section.compact(e).encode() + b"\n" for e in events)
        )
        fixture.save(
            self.live / "status.json",
            {
                "schema": "soil-fem-stages-job-status/1",
                "job_id": f.job["job_id"],
                "state": state,
                "reason": None,
                "stop_requested": False,
                "progress_events": len(events),
                "last_progress": events[-1]["progress"],
            },
        )

    def test_viewer_template_is_stable_during_a_recording(self):
        rec = ms.Recorder(self.live, self.out, [25, 50], keep=True)
        self.assertFalse(rec.poll())
        self.publish(2)
        with patch.object(
            Path, "read_text", side_effect=AssertionError("template reloaded")
        ):
            self.assertTrue(rec.poll())
        html = (self.out / "index.html").read_text(encoding="utf8")
        self.assertNotIn("__STATUS__", html)
        self.assertNotIn("__FRAME__", html)
        self.assertIn("計算途中の保存値", html)
        self.assertEqual(ms.section.TEMPLATE.count("__SLOPE__"), 1)
        with self.assertRaisesRegex(ValueError, "terminal section template"):
            ms.section.final_template(ms.section.TEMPLATE.replace("<th>世代</th>", ""))
        replay = ms.Recorder(self.live, self.out, [25, 50], verify=True)
        self.assertEqual(replay.page, html.encode())

    def test_grouping_and_replay(self):
        self.publish(1, extra=True)
        rec = ms.Recorder(self.live, self.out, [20, 25, 50], keep=True)
        self.assertFalse(rec.poll())
        self.assertEqual(rec.pending, [50])
        self.assertEqual(
            rec.matched,
            [{"generation": 1, "targets_percent": [20, 25], "progress": 0.25}],
        )
        with patch.object(ms.progress, "snapshot", side_effect=AssertionError):
            self.assertFalse(rec.poll())
        self.publish(2)
        self.assertTrue(rec.poll())
        self.assertEqual(rec.pending, [])
        replay = ms.section.collect(
            self.f.mesh, [self.out / "generation-1", self.out / "generation-2"]
        )
        self.assertEqual(
            (self.out / "index.html").read_text(encoding="utf8"),
            ms.section.render(replay),
        )
        report = json.loads((self.out / "snapshots.json").read_bytes())
        self.assertEqual(report["snapshots"], [f["summary"] for f in replay["frames"]])
        self.assertEqual(report["milestones"], rec.matched)
        self.assertEqual(report["pending_percent"], [])

    def test_resume_reconstructs_from_original_slots_without_replacing_history(self):
        targets = [20, 25, 50, 90]
        initial = ms.Recorder(self.live, self.out, targets, keep=True)
        self.assertFalse(initial.poll())
        archive = self.out / "generation-1"
        old = {p.name: p.read_bytes() for p in archive.iterdir()}
        restored = ms.Recorder(self.live, self.out, targets, resume=True)
        self.assertTrue(restored.keep)
        self.assertEqual(restored.pending, [50, 90])
        self.assertFalse(restored.poll())
        self.publish(2)
        self.assertFalse(restored.poll())
        replay = ms.Recorder(self.live, self.out, targets, resume=True)
        self.assertEqual(replay.pending, [90])
        self.assertEqual(replay.matched, restored.matched)
        self.assertEqual(old, {p.name: p.read_bytes() for p in archive.iterdir()})
        other = self.out.with_name("uninterrupted")
        self.publish(1)
        regular = ms.Recorder(self.live, other, targets, keep=True)
        regular.poll()
        self.publish(2)
        regular.poll()
        for name in ("index.html", "snapshots.json"):
            self.assertEqual(
                (other / name).read_bytes(), (self.out / name).read_bytes()
            )

    def test_replay_checks_published_trials_and_advanced_job_before_adding(self):
        targets = [25, 50]
        ms.Recorder(self.live, self.out, targets, keep=True).poll()
        self.publish(1, wrong_force=True)
        with self.assertRaisesRegex(ValueError, "solver history differs"):
            ms.Recorder(self.live, self.out, targets, resume=True)
        self.publish(2)
        self.assertTrue(ms.Recorder(self.live, self.out, targets, resume=True).poll())
        self.publish(1)
        with self.assertRaisesRegex(ValueError, "ahead|archived generation"):
            ms.Recorder(self.live, self.out, targets, resume=True)

    def test_resume_refuses_changed_targets_stop_incomplete_and_edited_outputs(self):
        targets = [25, 50]
        ms.Recorder(self.live, self.out, targets, keep=True).poll()

        def resume(desired=targets):
            return ms.Recorder(self.live, self.out, desired, resume=True)

        with self.assertRaisesRegex(ValueError, "viewer was changed"):
            resume([25, 55])
        with self.assertRaisesRegex(ValueError, "missed its target"):
            resume([30, 50])
        stop = self.out / "stop"
        stop.touch()
        with self.assertRaisesRegex(ValueError, "stop request"):
            resume()
        self.assertTrue(stop.is_file())
        stop.unlink()
        pending = self.out / ".writing-2"
        pending.mkdir()
        with self.assertRaisesRegex(ValueError, "complete archives"):
            resume()
        pending.rmdir()
        for name, reason in [
            ("snapshots.json", "viewer was changed"),
            ("index.html", "viewer was changed"),
            ("generation-1/job.json", "does not belong"),
            ("generation-1/recovery-checkpoint-1.json", "digest mismatch"),
        ]:
            path = self.out / name
            raw = path.read_bytes()
            path.write_bytes(raw + b" ")
            with self.assertRaisesRegex(ValueError, reason):
                resume()
            self.assertEqual(path.read_bytes(), raw + b" ")
            path.write_bytes(raw)

    def test_read_only_replay_works_while_stopped_and_never_publishes(self):
        targets = [20, 50]
        ms.Recorder(self.live, self.out, targets, keep=True).poll()
        self.publish(2)
        stop = self.out / "stop"
        stop.touch()
        with patch.object(ms.progress, "publish", side_effect=AssertionError):
            ms.monitor(self.live, self.out, targets, verify=True)
            r = ms.Recorder(self.live, self.out, targets, verify=True)
            with self.assertRaisesRegex(ValueError, "cannot record"):
                r.poll()
            self.assertEqual(r.pending, [50])
        self.assertTrue(stop.is_file())
        self.assertFalse((self.out / "generation-2").exists())
        for opts in ({"watch": 60}, {"resume": True}, {"keep": True}):
            with self.assertRaises(ValueError):
                ms.monitor(self.live, self.out, targets, verify=True, **opts)

    def test_resume_requires_original_archives(self):
        ms.Recorder(self.live, self.out, [20, 50]).poll()
        with self.assertRaisesRegex(ValueError, "complete archives"):
            ms.Recorder(self.live, self.out, [20, 50], resume=True)

    def test_does_not_cross_on_a_trial_or_unpublished_slot(self):
        self.publish(1, extra=True)
        rec = ms.Recorder(self.live, self.out, [50])
        pointer = self.live / "recovery.json"
        raw = pointer.read_bytes()
        pointer.unlink()
        self.assertFalse(rec.poll())
        pointer.write_bytes(raw)
        self.assertFalse(rec.poll())
        self.assertEqual(list(self.out.iterdir()), [])
        self.publish(2)
        self.assertTrue(rec.poll())
        self.assertEqual(len(rec.sections.frames), 1)
        self.assertFalse((self.out / "generation-2").exists())

    def test_rotation_is_retried_without_including_a_stale_frame(self):
        rec = ms.Recorder(self.live, self.out, [25, 50])
        read = ms.section.read_snapshot

        def rotate(*args):
            result = read(*args)
            self.publish(2)
            return result

        with patch.object(ms.section, "read_snapshot", side_effect=rotate):
            self.assertFalse(rec.poll())
            self.assertEqual(rec.sections.frames, [])
        self.assertTrue(rec.poll())
        self.assertEqual(
            rec.matched,
            [{"generation": 2, "targets_percent": [25, 50], "progress": 0.5}],
        )

    def test_trace_must_match_and_slot_must_be_intact(self):
        self.publish(1, wrong_force=True)
        rec = ms.Recorder(self.live, self.out, [25])
        with self.assertRaisesRegex(ValueError, "accepted solver history"):
            rec.poll()
        self.publish(1)
        with (self.live / "recovery-checkpoint-1.json").open("ab") as f:
            f.write(b" ")
        with self.assertRaisesRegex(ValueError, "digest mismatch"):
            rec.poll()
        self.assertEqual(list(self.out.iterdir()), [])

    def test_limits_stop_and_terminal_state(self):
        for targets in (
            [],
            [10, 10],
            [80, 60],
            [0],
            [100],
            [float("nan")],
            list(range(1, 22)),
        ):
            with self.assertRaisesRegex(ValueError, "percentages"):
                ms.Recorder(self.live, self.out, targets)
        with self.assertRaisesRegex(ValueError, "outside"):
            ms.Recorder(self.live, self.live / "out", [25])
        rec = ms.Recorder(self.live, self.out, [30])
        self.assertFalse(rec.poll())
        self.publish(1, state="failed")
        self.assertTrue(rec.poll())
        self.assertEqual(rec.pending, [30])
        self.publish(2)
        (self.out / "stop").touch()
        self.assertTrue(rec.poll())
        self.assertEqual(rec.pending, [30])

    def test_preserves_manual_edits(self):
        rec = ms.Recorder(self.live, self.out, [25, 50])
        self.assertFalse(rec.poll())
        page = self.out / "index.html"
        page.write_bytes(b"manual")
        self.publish(2)
        with self.assertRaisesRegex(ValueError, "viewer was changed"):
            rec.poll()
        self.assertEqual(page.read_bytes(), b"manual")
        report = json.loads((self.out / "snapshots.json").read_bytes())
        self.assertEqual(len(report["snapshots"]), 1)
        self.assertEqual(rec.pending, [50])

    def test_force_gate_uses_stricter_ground_tolerance(self):
        self.f.runs[0]["geostatic"]["attempts"][1]["relative_force_residual"] = 2e-9
        self.publish(1)
        rec = ms.Recorder(self.live, self.out, [25])
        with self.assertRaisesRegex(ValueError, "solver history differs"):
            rec.poll()
        self.assertEqual(list(self.out.iterdir()), [])

    def test_new_generation_cannot_go_backwards(self):
        self.publish(2)
        rec = ms.Recorder(self.live, self.out, [60])
        self.assertFalse(rec.poll())
        self.publish(1)
        with self.assertRaisesRegex(ValueError, "stale recovery"):
            rec.poll()
