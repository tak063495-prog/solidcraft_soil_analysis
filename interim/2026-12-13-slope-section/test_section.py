"""Small, synthetic recovery slots plus checks on the recorded slope example."""

import copy
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
import slope_section as sec


def save(path, value):
    raw = sec.compact(value).encode()
    path.write_bytes(raw)
    return sec.sha(raw)


def tetra(corners):
    p = np.asarray(corners, dtype=float)
    mids = [(p[i] + p[j]) / 2 for i, j in sec.EDGES]
    return {
        "axis": "z_up",
        "units": "m-kN-kPa",
        "quadrature_order": 3,
        "tetrahedra10": [list(range(10))],
        "nodes": np.vstack([p, mids]).tolist(),
    }


def trial(i, accepted=True):
    return {
        "progress_from": (i - 1) / 4,
        "progress_to": i / 4,
        "stage": "geostatic_equilibration",
        "accepted": accepted,
        "newton_iterations": 2 if accepted else None,
        "linear_solves": [{"iterations": 8}] * 2,
        "relative_force_residual": 1e-10,
        "committed_state_unchanged_on_rejection": not accepted,
    }


class Snapshot(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name)
        self.mesh = self.root / "mesh.json"
        self.a = self.root / "a"
        self.b = self.root / "b"
        self.out = self.root / "html"
        xyz = np.array([[0, 0, 0], [2, 0, 0], [0, 0, 3], [0, 1, 0]])
        mesh_sha = save(self.mesh, tetra(xyz))
        identity = {"solver_binary_sha256": "0" * 64}
        binding = {
            "files_sha256": {
                "inputs/mesh.json": mesh_sha,
                "solver/soil-fem-3d.exe": "0" * 64,
            },
            "parent_job_id": None,
            "checkpoint_interval": 1,
            "identity": identity,
        }
        self.job = {
            "job_id": sec.sha(sec.compact(binding).encode()),
            "binding": binding,
            "schema": "soil-fem-stages-job/1",
        }
        points = [
            {
                "element_index": 0,
                "local_index": i,
                "weight_m3": w,
                "position_m": ([x, y, z] @ (xyz[1:] - xyz[:1])).tolist(),
            }
            for i, (x, y, z, w) in enumerate(sec.volume_rule())
        ]
        seed = {
            "active_elements": [True],
            "stage_index": 0,
            "material_states": [
                {
                    "last_return": "elastic",
                    "equivalent_plastic_strain": 0.0,
                    "effective_stress_compression_positive_kpa": [1, 2, 3, 0, 0, 0],
                }
                for _ in points
            ],
            "displacement_m": [[1.0, 0.0, 0.0] for _ in range(10)],
        }
        self.runs = []
        for i, folder in enumerate((self.a, self.b), 1):
            folder.mkdir()
            save(folder / "job.json", self.job)
            s = copy.deepcopy(seed)
            s["stage_progress"] = i / 4
            s["displacement_m"][7][2] = -0.004 * i
            s["material_states"][3]["last_return"] = "shear_face"
            s["material_states"][3]["equivalent_plastic_strain"] = 0.001 * i
            s["material_states"][4]["equivalent_plastic_strain"] = 0.0015
            r = {
                "schema": "soil-fem-stage-result/4",
                "complete": False,
                "frames": [],
                "attempts": [],
                "provenance": identity,
                "integration_points": points,
                "last_committed": s,
                "failure_reason": "checkpoint_requested",
                "case": {"settings": {"relative_force_tolerance": 1e-8}},
                "geostatic": {
                    "complete": False,
                    "progress": i / 4,
                    "seed": seed,
                    "failure_reason": "checkpoint_requested",
                    "last_committed": s,
                    "attempts": [trial(1, False)] + [trial(k + 1) for k in range(i)],
                },
            }
            self.runs.append(r)
            self.write_slot(folder, r, i)

    def write_slot(self, folder, run, i):
        name = f"recovery-checkpoint-{i % 2}.json"
        digest = sec.sha(sec.compact(run).encode())
        sha = save(
            folder / name,
            {
                "schema": "soil-fem-checkpoint/1",
                "run": run,
                "identity": run["provenance"],
                "run_sha256": digest,
            },
        )
        save(
            folder / "recovery.json",
            {
                "job_id": self.job["job_id"],
                "schema": "soil-fem-stages-recovery/1",
                "generation": i,
                "checkpoint": name,
                "checkpoint_sha256": sha,
                "run_sha256": digest,
            },
        )

    def test_geometry(self):
        xyz, _, v, ids, view = sec.section(json.loads(self.mesh.read_bytes()))
        self.assertEqual([7, 8, 9], ids)
        self.assertAlmostEqual(1, v[0])
        self.assertAlmostEqual(0.75, view["area_m2"])
        self.assertTrue(np.all(xyz[ids, 1] == 0.5))
        *_, ids, view = sec.section(tetra([[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 1, 3]]))
        self.assertEqual(4, len(ids))
        self.assertAlmostEqual(1.5, view["area_m2"])

    def test_thickness_and_order(self):
        mesh = tetra([[0, 0, 0], [2, 0.4, 0], [0, 0, 3], [0, 1, 0]])
        with self.assertRaisesRegex(ValueError, "one layer"):
            sec.section(mesh)
        mesh["quadrature_order"] = 4
        with self.assertRaisesRegex(ValueError, "order-3"):
            sec.section(mesh)

    def test_exact_point_moments(self):
        rule = sec.volume_rule()
        self.assertEqual(rule.shape, (27, 4))
        for a in range(6):
            for b in range(6 - a):
                for c in range(6 - a - b):
                    exact = (
                        6
                        * math.prod(math.factorial(i) for i in (a, b, c))
                        / math.factorial(3 + a + b + c)
                    )
                    approx = (
                        rule[:, 3] * np.prod(rule[:, :3] ** [a, b, c], axis=1)
                    ).sum()
                    self.assertAlmostEqual(exact, approx, places=14)

    def test_moving_peak(self):
        d = sec.collect(self.mesh, [self.a, self.b])
        a, b = d["frames"]
        self.assertEqual(a["summary"]["peak"]["point"], 4)
        self.assertEqual(b["summary"]["peak"]["point"], 3)
        self.assertAlmostEqual(b["summary"]["displacement"]["norm_mm"], 8)
        self.assertEqual(b["vectors"][0], [0, -8])
        self.assertEqual(b["summary"]["rejected"], 1)
        self.assertEqual(b["summary"]["accepted_newton"], 4)
        self.assertEqual(b["summary"]["accepted_linear_iterations"], 32)
        # Per-point growth is not the difference of the two maxima.
        np.testing.assert_allclose(b["fields"], [[2000, 40, 1, 2]])
        self.assertNotEqual(b["summary"]["nonelastic_fraction_volume"], 1 / 27)
        alone = sec.collect(self.mesh, [self.b])["frames"][0]
        self.assertEqual(alone["summary"]["from_progress"], 0)

    def test_rotation_during_read(self):
        read = Path.read_bytes
        ptr = self.a / "recovery.json"

        def unstable(path):
            old = read(path)
            if path.name.startswith("recovery-checkpoint"):
                ptr.write_bytes(read(ptr) + b" ")
            return old

        with (
            patch.object(Path, "read_bytes", unstable),
            self.assertRaisesRegex(ValueError, "changed while reading"),
        ):
            sec.collect(self.mesh, [self.a])

    def test_file_damage(self):
        path = self.a / "recovery-checkpoint-1.json"
        path.write_bytes(path.read_bytes() + b" ")
        with self.assertRaisesRegex(ValueError, "digest"):
            sec.collect(self.mesh, [self.a])
        self.mesh.write_bytes(self.mesh.read_bytes() + b" ")
        with self.assertRaisesRegex(ValueError, "mesh or solver"):
            sec.collect(self.mesh, [self.a])

    def test_wrong_metadata(self):
        path = self.a / "recovery.json"
        original = json.loads(path.read_bytes())
        for key, value in [
            ("job_id", "abc"),
            ("generation", True),
            ("checkpoint", "../x"),
            ("checkpoint", "recovery-checkpoint-0.json"),
            ("run_sha256", "0" * 64),
        ]:
            save(path, {**original, key: value})
            with self.subTest(key=key), self.assertRaises(ValueError):
                sec.collect(self.mesh, [self.a])

    def test_changed_job(self):
        self.job["binding"]["checkpoint_interval"] = 2
        save(self.a / "job.json", self.job)
        with self.assertRaisesRegex(ValueError, "binding mismatch"):
            sec.collect(self.mesh, [self.a])

    def test_history(self):
        for order in [[self.a, self.a], [self.b, self.a]]:
            with self.assertRaisesRegex(ValueError, "prefix"):
                sec.collect(self.mesh, order)
        run = self.runs[1]
        run["geostatic"]["attempts"][1]["relative_force_residual"] = 1e-11
        self.write_slot(self.b, run, 2)
        with self.assertRaisesRegex(ValueError, "prefix"):
            sec.collect(self.mesh, [self.a, self.b])

    def test_displacement_predictor_requires_matching_history(self):
        for i, run in enumerate(self.runs):
            geo = run["geostatic"]
            old = geo["seed"] if not i else self.runs[0]["last_committed"]
            point = {"progress": i / 4, "displacement_m": old["displacement_m"]}
            geo["secant_previous"] = point
            with self.assertRaises(ValueError):
                sec.checked_history(run, i + 1, [])
            run["case"]["settings"]["geostatic_secant"] = True
            sec.checked_history(run, i + 1, [])
            for changed in (
                None,
                point | {"progress": (i + 1) / 4},
                point | {"displacement_m": []},
                point | {"displacement_m": [[0, 0, float("nan")]] * 10},
            ):
                geo["secant_previous"] = changed
                with self.assertRaises(ValueError):
                    sec.checked_history(run, i + 1, [])
            geo["secant_previous"] = point
        origin = self.runs[0]["geostatic"]["secant_previous"]
        origin["displacement_m"] = self.runs[0]["last_committed"]["displacement_m"]
        with self.assertRaisesRegex(ValueError, "origin"):
            sec.checked_history(self.runs[0], 1, [])

    def test_invalid_fields(self):
        r = self.runs[1]
        state = r["last_committed"]
        for obj, key, bad in [
            (r, "complete", True),
            (r["geostatic"], "progress", 1),
            (
                r["geostatic"]["attempts"][0],
                "committed_state_unchanged_on_rejection",
                False,
            ),
            (r["geostatic"]["attempts"][2], "relative_force_residual", 1e-4),
            (state, "active_elements", [False]),
            (state, "displacement_m", [[1, 2, 3]]),
            (r["integration_points"][0], "weight_m3", 1),
            (r["integration_points"][0], "local_index", 1),
            (r["integration_points"][0], "position_m", [1, 2, 3]),
            (state["material_states"][3], "last_return", "bad"),
            (state["material_states"][3], "equivalent_plastic_strain", 0),
        ]:
            old = obj[key]
            obj[key] = bad
            self.write_slot(self.b, r, 2)
            obj[key] = old
            with self.subTest(key=key), self.assertRaises(ValueError):
                sec.collect(self.mesh, [self.a, self.b])

    def test_safe_export(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            sec.export(self.mesh, [self.a], self.a / "export")
        sec.export(self.mesh, [self.a], self.out)
        self.assertIn(
            "soil-fem-slope-snapshot/1",
            (self.out / "index.html").read_text(encoding="utf8"),
        )
        with self.assertRaisesRegex(ValueError, "new directory"):
            sec.export(self.mesh, [self.a], self.out)
        self.assertNotIn(
            "</script><script>attack", sec.render({"name": "</script><script>attack"})
        )

    def test_archive_last_generation(self):
        sec.export(self.mesh, [self.a, self.b], self.out, keep_last=True)
        archive = self.out / "saved-slot"
        self.assertEqual(
            {p.name for p in archive.iterdir()},
            {"job.json", "recovery.json", "recovery-checkpoint-0.json"},
        )
        for p in archive.iterdir():
            self.assertEqual(p.read_bytes(), (self.b / p.name).read_bytes())
        self.assertEqual(
            sec.collect(self.mesh, [self.a, archive]),
            sec.collect(self.mesh, [self.a, self.b]),
        )

    def test_archived_page(self):
        for folder in (HERE, HERE / "aitken"):
            with self.subTest(folder=folder):
                self.check_archived_page(folder)

    def check_archived_page(self, folder):
        page = (folder / "index.html").read_text(encoding="utf8")
        d = json.loads(page.split('type="application/json">')[1].split("</script>")[0])
        self.assertEqual(sec.render(d), page)
        self.assertEqual(
            {**d["info"], "snapshots": [f["summary"] for f in d["frames"]]},
            json.loads((folder / "snapshots.json").read_bytes()),
        )
        self.assertEqual(len(d["view"]["polygons"]), 4800)
        self.assertEqual(len(d["view"]["nodes"]), 3321)
        for f in d["frames"]:
            self.assertEqual(len(f["fields"]), 4800)
            self.assertEqual(len(f["vectors"]), 3321)
            self.assertEqual(
                sum(v[2] for v in f["fields"]),
                129600 - f["summary"]["return_counts"]["elastic"],
            )
            for i, key in enumerate(("peak", "growth")):
                self.assertAlmostEqual(
                    max(v[i] for v in f["fields"]), f["summary"][key]["value"] * 1e6
                )

    def test_recorded_slope(self):
        d = json.loads((HERE / "snapshots.json").read_bytes())
        self.assertEqual(d["elements"], 4800)
        self.assertAlmostEqual(d["area_m2"], 220)
        self.assertAlmostEqual(d["volume_m3"], 220)
        a, b, c = d["snapshots"]
        self.assertEqual([s["generation"] for s in (a, b, c)], [4, 5, 15])
        self.assertEqual(b["accepted_newton"] - a["accepted_newton"], 71)
        self.assertEqual(
            b["accepted_linear_iterations"] - a["accepted_linear_iterations"], 36756
        )
        self.assertEqual(c["peak"]["point"], 58697)
        self.assertAlmostEqual(c["peak"]["value"] * 1e6, 427.606394903)
        for s in (a, b, c):
            self.assertEqual(sum(s["return_counts"].values()), 129600)
            self.assertLessEqual(s["residual"], 1e-8)
            self.assertEqual(s["rejected"], 5)
            self.assertEqual(s["accepted"], s["generation"] * 8)


if __name__ == "__main__":
    unittest.main()
