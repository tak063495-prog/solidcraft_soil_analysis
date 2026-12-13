"""Exercise the real stage job CLI, progress log and inherited attempts."""

import hashlib
import io
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import export_stage_diagnostics as diag
import inspect_stage_progress as progress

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
    p = subprocess.run([SOLVER, *args], capture_output=True, check=False)
    if p.returncode != code:
        raise AssertionError((args, p.returncode, p.stdout, p.stderr))


class ProgressCosts(unittest.TestCase):
    def test_coordinate_decisions_are_separate_from_the_iteration_count(self):
        base = {"stage_index": 0, "stage": "geostatic_equilibration", "progress": 0.5}
        report = {
            "method": "csr_gmres_ilu0_then_ilut",
            "iterations": 1501,
            "true_relative_residual": 9e-11,
            "restarts": 3,
            "dimension": 20,
            "elapsed_seconds": 1.5,
            "coordinate_polish": {
                "iteration": 1501,
                "updates": [12, 6, 3, 1],
                "used": True,
                "original_residual": 1.6e-10,
                "trial_residual": 9e-11,
                "compensated_before": 8e-11,
                "compensated_after": 6e-11,
            },
        }
        events = [
            {**base, "kind": "attempt_started"},
            {
                **base,
                "kind": "newton",
                "relative_force_residual": 1e-4,
                "newton_iteration": 0,
                "maximum_material_partitions": 1,
            },
            {
                **base,
                "kind": "linear_solved",
                "newton_iteration": 0,
                "reason": None,
                "linear_solve": report,
            },
        ]

        def totals():
            return progress.linear_totals(
                progress.rows(events, False, compensate_after=3, polish_tolerance=1e-10)
            )

        costs = totals()
        self.assertEqual(
            (costs["polishAttempts"], costs["polishUsed"], costs["reportedIterations"]),
            (1, 1, 1501),
        )
        detail = report["coordinate_polish"]
        detail["compensated_after"] = 8e-11
        with self.assertRaisesRegex(ValueError, "correction"):
            totals()
        detail["used"] = False
        with self.assertRaisesRegex(ValueError, "correction"):
            totals()
        report["iterations"] = 1510
        self.assertEqual(totals()["polishUsed"], 0)
        report["restarts"] = 2
        with self.assertRaisesRegex(ValueError, "before compensation"):
            totals()
        report["restarts"] = 3
        detail["updates"].pop()
        with self.assertRaisesRegex(ValueError, "correction"):
            totals()

    def test_partition_growth_cannot_be_inferred_from_the_maximum(self):
        event = {
            "kind": "newton",
            "progress": 1.0,
            "newton_iteration": 0,
            "maximum_material_partitions": 4,
            "relative_force_residual": 0.05,
        }
        for reason, expected in (
            ("material_repartition_reset", "reset"),
            ("material_repartition_retain", "retain"),
            ("material_repartition_step", "step"),
        ):
            with self.subTest(reason=reason):
                sweeps = []
                with self.assertRaisesRegex(ValueError, "partition restart"):
                    diag.job_step([], dict(event, reason=reason), 0, 1)
                diag.job_step(sweeps, event, 0, 1)
                step = dict(event, newton_iteration=1, reason=reason)
                with self.assertRaisesRegex(ValueError, "partition restart"):
                    diag.job_step(sweeps, step, 0, 1)
                steps = sweeps[0]["steps"]
                steps[0]["solves"].append({"iterations": 30})
                with self.assertRaisesRegex(ValueError, "partition restart"):
                    diag.job_step(
                        sweeps, dict(step, maximum_material_partitions=3), 0, 1
                    )
                diag.job_step(sweeps, step, 0, 1)
                self.assertEqual(steps[1]["partitionRestart"], expected)
                diag.job_step(
                    sweeps,
                    dict(event, newton_iteration=2, maximum_material_partitions=8),
                    0,
                    1,
                )
                self.assertNotIn("partitionRestart", steps[2])

    @staticmethod
    def trial(start, tag, index=0):
        return {
            "start": start,
            "tag": tag,
            "stageIndex": index,
            "stage": f"stage-{index}",
            "linearIterations": 21,
            "linearSeconds": 0.25,
        }

    def test_retry_groups_do_not_cross_acceptance_or_stage_boundaries(self):
        t = self.trial
        rows = [
            t(0, "ok"),
            t(0.5, "gmres"),
            t(0.5, "newton"),
            t(0.5, "ok"),
            t(0, "verification", 1),
            t(0, "open", 1),
        ]
        rows[1]["failedLinear"] = {"iterations": 3000}
        early, current = progress.retries(rows)
        self.assertEqual((early["first"], early["last"]), (2, 4))
        self.assertEqual(early["reportedIterations"], 3063)
        self.assertEqual(early["linearSeconds"], 0.75)
        self.assertEqual((current["first"], current["last"]), (5, 6))
        self.assertEqual(current["reportedIterations"], 42)
        self.assertEqual(progress.retries(rows[:2]), [])

    def test_retry_pending_rejection_and_unknown_inherited_parent(self):
        t = self.trial
        rows = [
            t(None, "newton"),
            t(None, "ok"),
            t(0.5, "gmres"),
            t(0.5, "newton"),
        ]
        [group] = progress.retries(rows)
        self.assertEqual((group["first"], group["last"]), (3, 4))
        self.assertEqual(group["gmresLimitUnknown"], 1)
        self.assertEqual(group["reportedIterations"], 42)
        self.assertEqual(progress.retries([]), [])
        self.assertEqual(progress.retries([t(0, "newton"), t(0, "ok", 1)]), [])

    def test_gmres_rejection_is_additional_to_completed_solves(self):
        base = {"stage_index": 0, "stage": "geostatic_equilibration", "progress": 0.5}
        step = {
            **base,
            "kind": "newton",
            "relative_force_residual": 1e-4,
            "newton_iteration": 0,
            "maximum_material_partitions": 1,
        }
        events = [
            {**base, "kind": "attempt_started"},
            step,
            {
                **base,
                "kind": "linear_solved",
                "newton_iteration": 0,
                "reason": None,
                "linear_solve": {
                    "method": "csr_gmres_ilu0",
                    "true_relative_residual": 9e-11,
                    "iterations": 539,
                    "elapsed_seconds": 3.5,
                },
            },
            {**step, "newton_iteration": 1},
            {
                **base,
                "kind": "rejected",
                "reason": "GMRES iteration limit 3000; true residual=1.395e-10",
                "newton_iteration": None,
                "relative_force_residual": None,
            },
        ]
        prefix = progress.rows(events[:-1], resumed=False)
        self.assertEqual(progress.linear_totals(prefix)["reportedIterations"], 539)
        trials = progress.rows(events, resumed=False)
        self.assertIsNone(trials[0]["force"])
        self.assertEqual(trials[0]["failedLinear"]["residual"], 1.395e-10)
        costs = progress.linear_totals(trials)
        self.assertEqual(costs["linearIterations"], 539)
        self.assertEqual(costs["reportedIterations"], 3539)
        self.assertEqual(costs["gmresLimitIterations"], 3000)
        self.assertEqual(costs["linearSeconds"], 3.5)
        self.assertEqual(costs["gmresLimitCount"], 1)
        self.assertEqual(costs["gmresLimitUnknown"], 0)
        self.assertEqual((costs["ilutSwitches"], costs["completedSolves"]), (0, 1))
        self.assertNotIn("compensatedSolves", costs)
        for count, expected in ((2, 0), (3, 1), (4, 1)):
            events[2]["linear_solve"].update(method="csr_gmres_ilu0", restarts=count)
            rows = progress.rows(events, resumed=False, compensate_after=3)
            self.assertEqual(
                progress.linear_totals(rows)["compensatedSolves"], expected
            )
        for method, switched in (
            ("csr_gmres_ilu0", 0),
            ("csr_gmres_ilut", 0),
            ("csr_gmres_ilut_volume_first_rcm_up", 0),
            ("csr_gmres_ilu0_then_ilutx", 0),
            ("csr_gmres_ilu0_then_ilut", 1),
            ("csr_gmres_ilu0_then_ilut_volume_first_rcm_up", 1),
            ("csr_gmres_ilu0_then_ilut_volume_first_rcm_up_zero_increment_gauge", 1),
        ):
            events[2]["linear_solve"].update(method=method, iterations=1100)
            rows = progress.rows(events, resumed=False)
            totals = progress.linear_totals(rows)
            self.assertEqual(rows[0]["ilutSwitches"], switched)
            self.assertEqual(totals["ilutSwitches"], switched)
            self.assertEqual(totals["completedSolves"], 1)
            self.assertEqual(totals["reportedIterations"], 4100)
        events[2]["linear_solve"].update(method="csr_gmres_ilu0", iterations=539)
        events[-1]["reason"] = "GMRES iteration limit without count"
        unknown = progress.linear_totals(progress.rows(events, resumed=True))
        self.assertEqual(unknown["gmresLimitUnknown"], 1)
        self.assertEqual(unknown["reportedIterations"], 539)

    def test_reject_invalid_limit_or_residual(self):
        for failed in ("0; true residual=0.3", "5; true residual=1e999"):
            with self.assertRaises(ValueError):
                diag.gmres_limit("GMRES iteration limit " + failed)
        self.assertIsNone(diag.gmres_limit("Newton iteration limit 35"))


class BoundaryLimits(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(
            (EXAMPLES / "stages-joint-water-refined.json").read_bytes()
        )
        self.refinements = self.case["settings"]["boundary_refinements"]

    def parsed_phases(self):
        raw = json.dumps({"case": self.case}).encode()
        record, digest = diag.read(io.BytesIO(raw))
        self.assertEqual(digest, hashlib.sha256(raw).hexdigest())
        case = record["case"]
        stages = [{"kind": "geostatic"}, *(dict(s) for s in case["stages"])]
        diag.integration_limits(case, stages)
        return stages

    def test_effective_limits_and_stage_zero(self):
        phases = self.parsed_phases()
        self.assertEqual(
            [p["minimumContactSubsteps"] for p in phases], [4, 4, 4, 8, 4, 8, 4]
        )
        base = self.case["settings"]["minimum_increment"]
        self.assertEqual(
            [p.get("minimumIncrement", base) for p in phases],
            [base, base, base / 4, base, base, base, base],
        )
        del self.case["settings"]["boundary_refinements"]
        del self.case["joint_system"]["global_step_control"]
        for p in self.parsed_phases():
            self.assertNotIn("minimumContactSubsteps", p)
            self.assertNotIn("minimumIncrement", p)

    def test_closed_slip_only_on_the_selected_stage(self):
        self.refinements["recontact"] = {"weight_closed_slip": True}
        self.assertEqual(
            [
                i
                for i, row in enumerate(self.parsed_phases())
                if row.get("weightClosedSlip")
            ],
            [3],
        )
        self.case["joint_system"]["global_step_control"]["path_error"][
            "resolve_slip_path"
        ] = False
        with self.assertRaisesRegex(ValueError, "requires resolve_slip_path"):
            self.parsed_phases()

    def test_arbitrary_stage_names_are_not_parser_paths(self):
        for name in ("open.item", "__proto__", "geostatic_equilibration", "a</script>"):
            old = self.case["stages"][1]["name"]
            self.case["stages"][1]["name"] = name
            self.refinements[name] = self.refinements.pop(old)
            self.refinements[name]["minimum_contact_substeps"] = 16
            phases = self.parsed_phases()
            self.assertEqual(phases[2]["minimumContactSubsteps"], 16)
            self.assertEqual(phases[0]["minimumContactSubsteps"], 4)

    def test_reject_invalid_overrides(self):
        for bad in (
            {},
            None,
            {"unexpected": 1},
            {"weight_closed_slip": False},
            {"weight_closed_slip": 1},
            {"minimum_increment": 0},
            {"minimum_increment": 1},
            {"minimum_contact_substeps": True},
            {"minimum_contact_substeps": 3},
            {"minimum_contact_substeps": 50_001},
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.refinements["open"] = bad
                self.parsed_phases()
        self.refinements["open"] = {"minimum_contact_substeps": 8}
        self.case["stages"][1]["kind"] = "excavate"
        with self.assertRaisesRegex(ValueError, "unknown boundary stage"):
            self.parsed_phases()
        self.case["stages"][1]["kind"] = "boundary"
        self.case["joint_system"]["global_step_control"]["path_error"][
            "contact_history_bisection"
        ] = True
        with self.assertRaisesRegex(ValueError, "substep floor"):
            self.parsed_phases()
        del self.case["joint_system"]["global_step_control"]
        with self.assertRaisesRegex(ValueError, "missing JOINT"):
            self.parsed_phases()

    def test_duplicate_map_entry_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "duplicate diagnostic field"):
            diag.read(
                io.BytesIO(
                    b'{"case":{"settings":{"boundary_refinements":{"x":{},"x":{}}}}}'
                )
            )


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

    def copy_progress(self, source):
        folder = self.copy(source)
        (folder / "inputs").mkdir()
        for name in ("case.json", "ground.json"):
            shutil.copyfile(source / "inputs" / name, folder / "inputs" / name)
        for f in source.glob("recovery*.json"):
            shutil.copyfile(f, folder / f.name)
        return folder

    def test_compensation_counts_only_the_restarts_actually_reached(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            job = base / "compensated"
            source = EXAMPLES / "stages-geostatic-column.json"
            case = json.loads(source.read_bytes())
            settings = case["settings"]
            settings["initial_increment"] = 0.125
            options = settings["linear_solver"]["options"]
            options.update(
                restart=2,
                compensate_after_restarts=1,
                ilut={"drop_tolerance": 0.001, "fill_limit": 20},
                ilut_after_restarts=1,
            )
            path = base / "case.json"
            path.write_text(json.dumps(case), encoding="utf8")
            invoke(
                "prepare-durable-stages-job",
                EXAMPLES / "mc-column-mesh.json",
                EXAMPLES / "ground-geostatic-mc-column.json",
                path,
                "2",
                job,
            )
            prepared = progress.snapshot(job)
            self.assertEqual(prepared["limits"]["gmres"]["compensateAfterRestarts"], 1)
            self.assertIn("used in 0/0", progress.describe(prepared))
            invoke("run-stages-job", job)
            finished = progress.snapshot(job, verify=True)
            reports = [
                json.loads(line)["progress"]["linear_solve"]
                for line in (job / "progress.jsonl").read_bytes().splitlines()
            ]
            expected = sum(1 for info in reports if info and info["restarts"] >= 1)
            self.assertGreater(expected, 0)
            self.assertEqual(finished["compensatedSolves"], expected)
            self.assertEqual(finished["ilutSwitches"], expected)
            self.assertIn(f"used in {expected}/", progress.describe(finished))

    def test_rechecked_step_in_progress_and_diagnostics(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            job = base / "recheck"
            mesh = json.loads((EXAMPLES / "mc-column-mesh.json").read_bytes())
            mesh["face_sets"] = {"top": [[8, 10, 11], [8, 9, 11]]}
            case = json.loads((EXAMPLES / "stages-geostatic-column.json").read_bytes())
            case["settings"].update(
                geostatic_retain_iterate=True,
                geostatic_recheck_step=True,
                geostatic_secant=True,
                material_maximum_substep=1e-5,
            )
            (base / "mesh.json").write_text(json.dumps(mesh), encoding="utf8")
            (base / "case.json").write_text(json.dumps(case), encoding="utf8")
            invoke(
                "prepare-stages-job",
                base / "mesh.json",
                EXAMPLES / "ground-geostatic-mc-column.json",
                base / "case.json",
                job,
            )
            invoke("run-stages-job", job)
            data = diag.job_data(job)
            live = progress.snapshot(job)
            sweeps = [
                row["sweeps"] for phase in data["phases"] for row in phase["trials"]
            ]
            self.assertEqual(sweeps, [r["sweeps"] for r in live["trials"]])
            self.assertTrue(
                any(
                    step.get("partitionRestart") == "step"
                    for trial in sweeps
                    for sweep in trial
                    for step in sweep["steps"]
                )
            )

    def test_mixed_and_projected_newton_criteria_and_repartition(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            mesh = json.loads(
                (EXAMPLES / "hardening-column-tet10-mesh.json").read_bytes()
            )
            mesh["face_sets"] = {"top": [[8, 10, 11], [8, 9, 11]]}
            (base / "mesh.json").write_text(json.dumps(mesh), encoding="utf8")
            case = json.loads((EXAMPLES / "stages-geostatic-column.json").read_bytes())
            for backend in ("mixed", "projected"):
                job = base / backend
                case["schema"] = f"soil-fem-{backend}-mcc-stages/1"
                (base / "case.json").write_text(json.dumps(case), encoding="utf8")
                invoke(
                    "prepare-stages-job",
                    base / "mesh.json",
                    EXAMPLES / "ground-geostatic-mcc-column.json",
                    base / "case.json",
                    job,
                )
                invoke("run-stages-job", job)
                data = diag.job_data(job)
                live = progress.snapshot(job)
                self.assertEqual(
                    data["resultSchema"], f"soil-fem-{backend}-mcc-stage-result/1"
                )
                sweeps = [
                    row["sweeps"] for phase in data["phases"] for row in phase["trials"]
                ]
                self.assertEqual(sweeps, [r["sweeps"] for r in live["trials"]])
                steps = sweeps[0][0]["steps"]
                self.assertTrue(
                    any(s.get("partitionRestart") == "retain" for s in steps)
                )
                self.assertTrue(
                    all(min(s["volume"], s["pressure"]) >= 0 for s in steps)
                )
                source = json.loads((job / "result.json").read_bytes())
                source["case"]["schema"] = "soil-fem-stages/1"
                with self.assertRaisesRegex(ValueError, "different MCC"):
                    diag.summarize(source)
                trace = job / "progress.jsonl"
                lines = [json.loads(line) for line in trace.read_bytes().splitlines()]
                first = next(
                    i
                    for i, r in enumerate(lines)
                    if r["progress"]["kind"] == "accepted"
                )
                end = lines[first - 1]["progress"]
                self.assertEqual(end["kind"], "newton")
                for value in (None, 0.5):
                    end["relative_pressure_residual"] = value
                    trace.write_bytes(
                        b"".join(json.dumps(r).encode() + b"\n" for r in lines)
                    )
                    with self.assertRaises(ValueError):
                        diag.job_data(job)

    def test_live_matches_completed_jobs_without_reading_the_result(self):
        for source in (self.paused, self.resumed, self.failed, self.durable):
            with self.subTest(job=source.name):
                completed = diag.job_data(source)
                live = progress.snapshot(source, verify=True)
                self.assertEqual(live["trace"]["sha256"], completed["job"]["sha256"])
                old = [
                    r for p in completed["phases"] for r in p["trials"] if "sweeps" in r
                ]
                self.assertEqual(len(live["trials"]), len(old))
                for r, a in zip(live["trials"], old, strict=True):
                    self.assertEqual(r["sweeps"], a["sweeps"])
                    self.assertEqual(r["target"], a["target"])
                    self.assertEqual(r["tag"], a["tag"])
                if source == self.resumed:
                    self.assertIsNone(live["trials"][0]["start"])
                    self.assertTrue(live["parent"])
                if source == self.durable:
                    self.assertTrue(live["recovery"]["verified"])
                    self.assertEqual(live["interval"], 2)
                    self.assertEqual(
                        live["recovery"]["accepted"], 2 * live["recovery"]["generation"]
                    )
                self.assertNotIn(
                    b'<meta http-equiv="refresh"', progress.render(live, 3)
                )

    def test_live_published_boundary_across_a_partial_write(self):
        folder = self.copy_progress(self.paused)
        path = folder / "progress.jsonl"
        lines = path.read_bytes().splitlines(keepends=True)
        original = json.loads((folder / "status.json").read_bytes())
        for i in range(len(lines) + 1):
            data = original | {
                "state": "running",
                "progress_events": i,
                "last_progress": json.loads(lines[i - 1])["progress"] if i else None,
            }
            (folder / "status.json").write_text(json.dumps(data))
            prefix = b"".join(lines[:i])
            path.write_bytes(prefix + b'{"seq')
            live = progress.snapshot(folder)
            self.assertEqual(live["trace"]["events"], i)
            self.assertEqual(
                live["trace"]["sha256"], hashlib.sha256(prefix).hexdigest()
            )
            self.assertIn(
                b'<meta http-equiv="refresh" content="3">', progress.render(live, 3)
            )
            if i:
                self.assertEqual(live["trials"][-1]["last"], i)
                path.write_bytes(prefix[:-1])
                with self.assertRaises(ValueError):
                    progress.snapshot(folder)
        path.write_bytes(b"".join(lines) + b'{"seq')
        (folder / "status.json").write_text(json.dumps(original))
        with self.assertRaises(ValueError):
            progress.snapshot(folder)

    def test_prepared_and_untouched(self):
        folder = self.copy_progress(self.paused)
        p = folder / "status.json"
        status = json.loads(p.read_bytes()) | {
            "state": "prepared",
            "progress_events": 0,
            "last_progress": None,
        }
        p.write_text(json.dumps(status))
        (folder / "progress.jsonl").unlink()
        self.assertEqual(progress.snapshot(folder)["trials"], [])
        for k, v in (
            ("progress_events", 1),
            ("job_id", "5" * 64),
            ("last_progress", {}),
        ):
            p.write_text(json.dumps(status | {k: v}))
            with self.assertRaises(ValueError):
                progress.snapshot(folder)
        p.write_text(json.dumps(status))
        (folder / "inputs/case.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "changed input"):
            progress.snapshot(folder)

    def test_recovery_is_bound_to_job_slot_and_generation(self):
        folder = self.copy_progress(self.durable)
        p = folder / "recovery.json"
        record = json.loads(p.read_bytes())
        for key, value in (
            ("checkpoint", "../checkpoint.json"),
            ("generation", 0),
            ("generation", record["generation"] + 200),
            ("job_id", "0" * 64),
        ):
            p.write_text(json.dumps(record | {key: value}))
            with self.assertRaises(ValueError):
                progress.snapshot(folder)
        p.write_text(json.dumps(record))
        (folder / record["checkpoint"]).write_bytes(b"bad")
        self.assertFalse(progress.snapshot(folder)["recovery"]["verified"])
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            progress.snapshot(folder, verify=True)
        with patch.object(
            progress,
            "pointer",
            side_effect=[None, p.read_bytes(), p.read_bytes(), p.read_bytes()],
        ):
            self.assertEqual(
                progress.snapshot(folder)["recovery"]["generation"],
                record["generation"],
            )

    def test_observer_cannot_overwrite_user_files_or_job(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "progress.html"
            with self.assertRaisesRegex(ValueError, "outside"):
                progress.monitor(self.durable, self.durable / "report.json", 0, False)
            progress.publish(out, b"old", None)
            with self.assertRaisesRegex(ValueError, "output exists"):
                progress.monitor(self.durable, out, 0, False)
            progress.publish(out, b"new", b"old")
            with self.assertRaisesRegex(ValueError, "changed"):
                progress.publish(out, b"other", b"old")
            self.assertEqual(out.read_bytes(), b"new")
            data = progress.snapshot(self.durable)
            data["failure"] = "</script><script>bad()</script>"
            self.assertNotIn(data["failure"].encode(), progress.render(data))

    def test_mixed_or_unordered_attempts_not_reported(self):
        stream = [
            json.loads(line)["progress"]
            for line in (self.failed / "progress.jsonl").read_bytes().splitlines()
        ]
        for lines in (
            [stream[1]],
            [stream[0], stream[0]],
            [stream[0], stream[1] | {"stage": "foreign"}],
            [stream[0], stream[1] | {"progress": 1.1}],
            [stream[0], stream[1] | {"newton_iteration": 2}],
        ):
            with self.assertRaises(ValueError):
                progress.rows(lines, False)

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
