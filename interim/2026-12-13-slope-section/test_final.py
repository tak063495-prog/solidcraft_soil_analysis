"""A completed geostatic frame must come from the same job and precede the hold."""

import copy
import csv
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


class Final(unittest.TestCase):
    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.f = f
        self.sections = sec.Sections(f.mesh)
        self.sections.add(f.job, *sec.read_snapshot(f.b, f.job))
        run = copy.deepcopy(f.runs[1])
        geo = run["geostatic"]
        state = geo["last_committed"]
        state["stage_progress"] = 1
        state["material_states"][3]["equivalent_plastic_strain"] = 0.005
        geo.update(
            complete=True,
            progress=1,
            failure_reason=None,
            final_relative_physical_force_residual=1e-10,
        )
        geo["attempts"].extend([fixture.trial(3), fixture.trial(4)])
        # Deliberately different held value so use of the wrong stage cannot pass.
        hold = copy.deepcopy(state)
        hold["material_states"][3]["equivalent_plastic_strain"] = 0.008
        run.update(
            complete=True,
            failure_reason=None,
            last_committed=hold,
            reference_displacement_m=state["displacement_m"],
            frames=[
                {"name": "initial_equilibrated", "state": copy.deepcopy(state)},
                {"name": "hold", "state": hold},
            ],
        )
        self.run_data = run
        self.record = {
            "generation": "final",
            "accepted": 4,
            "result_sha256": "1" * 64,
            "progress_sha256": "2" * 64,
        }

    def test_only_equilibrated_state(self):
        self.sections.add(self.f.job, self.record, self.run_data)
        data = self.sections.data()
        last = data["frames"][-1]["summary"]
        self.assertEqual(last["peak"]["value"], 0.005)
        self.assertEqual(last["from_progress"], 0.5)
        self.assertEqual(last["generation"], "final")
        self.assertNotIn("run_sha256", last)
        sec.write_view(self.f.out, data)
        self.assertEqual(slope_csv.load(self.f.out), data)
        with self.assertRaisesRegex(ValueError, "--final-job"):
            list(slope_points.samples(self.f.mesh, self.f.out))

    def test_combined_peaks_use_initial_equilibrium_instead_of_hold(self):
        f = self.f
        saved = f.root / "retained"
        sec.write_view(saved, self.sections.data())
        shutil.copytree(f.b, saved / "generation-2")
        with patch.object(
            slope_combine, "read_final", return_value=(self.record, self.run_data)
        ):
            slope_combine.export(
                f.mesh, [saved], f.out, final_job=f.root / "job", peaks=True
            )
        with patch.object(
            slope_points, "read_final", return_value=(self.record, self.run_data)
        ):
            slope_points.export(
                f.mesh,
                f.out,
                f.out / "peaks.csv",
                sources=[saved],
                final_job=f.root / "job",
                check=True,
            )
        with (f.out / "peaks.csv").open(encoding="ascii", newline="") as src:
            final = [
                row
                for row in csv.DictReader(src)
                if row["generation"] == "final" and row["point"] == "3"
            ]
        self.assertEqual(len(final), 1)
        self.assertEqual(float(final[0]["eq_plastic_microstrain"]), 5000)

    def test_wrong_terminal_values(self):
        for field, value in [
            ("complete", False),
            ("progress", 0.95),
            ("final_relative_physical_force_residual", 1e-3),
        ]:
            bad = copy.deepcopy(self.run_data)
            bad["geostatic"][field] = value
            with self.assertRaises(ValueError):
                self.sections.add(self.f.job, self.record, bad)
        with self.assertRaisesRegex(ValueError, "unmatched saved progress"):
            self.sections.add(self.f.job, dict(self.record, accepted=5), self.run_data)
        self.run_data["frames"][0]["state"] = self.run_data["last_committed"]
        with self.assertRaisesRegex(ValueError, "before further stages"):
            self.sections.add(self.f.job, self.record, self.run_data)

    def test_changed_prefix_and_reset_generation(self):
        self.run_data["geostatic"]["attempts"][0]["progress_to"] = 0.1
        with self.assertRaisesRegex(ValueError, "prefix"):
            self.sections.add(self.f.job, self.record, self.run_data)
        with self.assertRaisesRegex(ValueError, "unfinished"):
            sec.checked_history(self.run_data, 4, [])

    def test_refuse_running_and_foreign_jobs(self):
        for job_id, state in [
            (self.f.job["job_id"], "running"),
            ("2" * 64, "succeeded"),
        ]:
            status = {"state": state, "artifact": "result.json", "job_id": job_id}
            with (
                patch.object(
                    sec, "job_header", return_value=(self.f.job["binding"], status)
                ),
                self.assertRaisesRegex(ValueError, "completed job"),
            ):
                sec.read_final(self.f.root, self.f.job)

    def test_recorded_final_csv(self):
        folder = fixture.HERE / "secant-final"
        data = slope_csv.load(folder)
        self.assertEqual(
            data["frames"][:-1], slope_csv.load(fixture.HERE / "secant-xy1")["frames"]
        )
        last = data["frames"][-1]["summary"]
        self.assertEqual(
            [
                last[k]
                for k in (
                    "generation",
                    "progress",
                    "accepted",
                    "rejected",
                    "accepted_newton",
                )
            ],
            ["final", 1, 41, 4, 558],
        )
        self.assertEqual(
            last["sha256"],
            "c48b2a77d0a4d707762d4dce980b0f7c8ae7526cfa2dee2de2440839e8b14fd4",
        )
        self.assertEqual(last["peak"]["point"], 2805)
        self.assertEqual(last["growth"]["point"], 2994)
        with (folder / "peaks.csv").open(newline="", encoding="ascii") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 20)
        final = [r for r in rows if r["generation"] == "final"]
        self.assertEqual([int(r["point"]) for r in final], slope_points.selection(data))
        self.assertAlmostEqual(
            max(float(r["growth_microstrain_per_pct"]) for r in final),
            last["growth"]["value"] * 1e6,
        )
        self.assertEqual(list(slope_csv.rows(data, ids=[110]))[-1][0], "final")


if __name__ == "__main__":
    unittest.main()
