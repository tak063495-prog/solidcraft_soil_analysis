"""Solve regional and whole-contact cases, then inspect VTU and review fields."""

import copy
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import meshio
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import export_joint_review as review
import joint_birth_io
from joint_lifecycle import history_ledgers
from verify_joint_birth import fixture, shear_fixture, run_case

SOLVER = Path(
    os.environ.get(
        "SOIL_FEM_SOLVER",
        ROOT
        / "target/release"
        / ("soil-fem-3d.exe" if os.name == "nt" else "soil-fem-3d"),
    )
).resolve()
INPUT = HERE / "partial-face-rebirth"


def read(file):
    return json.loads(file.read_bytes())


def unpack(file):
    page = file.read_text(encoding="utf8")
    left, right = review.TEMPLATE.read_text(encoding="utf8").split("__JOINT_RESULT__")
    if not (page.startswith(left) and page.endswith(right)):
        raise ValueError("template and page differ")
    return json.loads(page[len(left) : -len(right)])


class ContactLedger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.work.cleanup)
        cls.folder = Path(cls.work.name)
        cls.path = cls.folder / "run.json"
        subprocess.run(
            [
                SOLVER,
                "solve-stages",
                INPUT / "mesh.json",
                INPUT / "ground.json",
                INPUT / "case.json",
                cls.path,
            ],
            check=True,
        )
        cls.result = read(cls.path)
        cls.data = review.build(cls.result, read(INPUT / "mesh.json"))

    def test_reference_input(self):
        manifest = read(
            ROOT
            / "interim/2026-11-25-joint-birth-projection-a02/evidence-manifest.json"
        )
        for name in ("case.json", "ground.json", "mesh.json"):
            digest = hashlib.sha256(
                (INPUT / name).read_bytes().replace(b"\r\n", b"\n")
            ).hexdigest()
            self.assertEqual(
                digest,
                manifest["entries"]["fresh/refusals/partial-face-rebirth/" + name][
                    "sha256"
                ],
            )

    def test_split_vtu_matches_each_owner_pair(self):
        out = self.folder / "vtu"
        joint_birth_io.export(INPUT / "mesh.json", self.path, out)
        for i, (generations, tied, active) in enumerate(
            [
                ([0] * 32, [1] * 32, [0] * 32),
                ([1] * 32, [0] * 32, [1] * 32),
                ([1] * 32, [1] * 32, [0] * 32),
                ([1] * 32, [0] * 16 + [1] * 16, [0] * 32),
                ([1] * 16 + [2] * 16, [0] * 32, [0] * 16 + [1] * 16),
            ]
        ):
            fields = meshio.read(out / f"joints-{i:03}.vtu").point_data
            np.testing.assert_array_equal(fields["joint_generation"], generations)
            np.testing.assert_array_equal(fields["joint_prebirth_tied"], tied)
            np.testing.assert_array_equal(fields["active"], active)
            np.testing.assert_array_equal(fields["birth_policy_code"], [1] * 32)
            self.assertEqual(
                read(out / f"joint-generations-{i:03}.json"),
                self.result["frames"][i]["state"]["joints"]["lifecycle"],
            )

    def test_partial_rebirth_review(self):
        self.assertTrue(self.data["birth"])
        history = [f["values"] for f in self.data["frames"]]
        self.assertEqual(
            [sum(v["status"] == "tied" for v in rows) for rows in history],
            [32, 0, 32, 16, 0],
        )
        for rows, n in zip(history, [0, 32, 0, 0, 16], strict=True):
            self.assertEqual(sum("pressure" in v for v in rows), n)
        for v in history[-1][:16]:
            self.assertEqual(
                v,
                dict(status="inactive", generation=1, archived=1, policy="stress_free"),
            )
        for v in history[-1][16:]:
            self.assertEqual((v["generation"], v["archived"]), (2, 1))
            self.assertEqual(v["initialPressure"], 0.0)
            self.assertIn(v["status"], review.STATUS)
        self.assertAlmostEqual(
            sum(
                p["weight"]
                for p, v in zip(self.data["points"], history[-1])
                if "pressure" in v
            ),
            0.5,
        )
        saved = unpack(ROOT / "docs/joint-review-rebirth.html")
        for a, b in zip(saved["frames"], self.data["frames"], strict=True):
            self.assertEqual(a["name"], b["name"])
            for x, y in zip(a["values"], b["values"], strict=True):
                self.assertEqual(
                    (x["status"], x["generation"]), (y["status"], y["generation"])
                )
                for k in ("pressure", "slip", "gap"):
                    self.assertAlmostEqual(x.get(k, 0), y.get(k, 0), places=7)

    def test_malformed_face(self):
        for k, value in [("owner_a", 4), ("face_index", 1), ("area_m2", 0.4)]:
            run = copy.deepcopy(self.result)
            slots = run["frames"][-1]["state"]["joints"]["lifecycle"]
            slots[0]["region"][k] = value
            with self.subTest(k=k), self.assertRaises(ValueError):
                review.build(run)

    def test_wrong_generation_or_frozen_work(self):
        for key in [
            "generation",
            "archive",
            "work",
            "index",
            "changed",
            "owner",
            "region",
            "active",
            "policy",
            "prior",
        ]:
            run = copy.deepcopy(self.result)
            frame = run["frames"][-1]
            slots = frame["state"]["joints"]["lifecycle"]
            archive = slots[1]["archived"][0]
            if key == "generation":
                slots[1]["generation"] = 1
            elif key == "archive":
                archive["generation"] = 2
            elif key == "work":
                archive["endpoint_work_kn_m"] = 0.0
            elif key == "index":
                archive["points"][0][0] = 0
            elif key == "changed":
                frame["state"]["joints"]["points"][0]["jump_m"][0] += 1e-3
            elif key == "owner":
                frame["state"]["active_elements"][3] = True
                frame["state"]["active_elements"][13] = True
                frame["state"]["active_elements"][4] = False
            elif key == "region":
                slots[1].pop("region")
            elif key == "active":
                frame["joint_results"]["points"][0]["active"] = True
            elif key == "policy":
                slots[1]["policy"] = "transfer_force"
            elif key == "prior":
                archive["points"][0][1]["jump_m"][0] += 1e-3
            with self.subTest(key=key), self.assertRaises(ValueError):
                history_ledgers(run)

    def test_no_output_on_invalid_archive(self):
        run = copy.deepcopy(self.result)
        run["frames"][-1]["state"]["joints"]["lifecycle"].pop()
        p = self.folder / "bad.json"
        p.write_text(json.dumps(run))
        out = self.folder / "invalid"
        with self.assertRaises(ValueError):
            joint_birth_io.export(INPUT / "mesh.json", p, out)
        with self.assertRaises(ValueError):
            review.export(p, out)
        self.assertFalse(out.exists())

    def test_dry_tri3_and_wet_tri6(self):
        for i, (quadratic, water) in enumerate([(False, None), (True, "prescribed")]):
            mesh, ground, case = fixture("stress_free", quadratic, water)
            d = self.folder / str(i)
            run, _, _ = run_case(SOLVER, d, mesh, ground, case)
            path = d / "review.html"
            review.export(d / "run.json", path, d / "mesh.json", SOLVER)
            result = unpack(path)
            self.assertEqual(len(result["points"]), 32 if quadratic else 6)
            self.assertIs(result["wet"], water is not None)
            self.assertEqual(result["frames"][0]["values"][0]["status"], "tied")
            self.assertNotIn("water", result["frames"][0]["values"][0])
            v = result["frames"][-1]["values"][0]
            if water:
                self.assertEqual(v["source"], water)
                self.assertAlmostEqual(v["pressure"] + v["water"], v["total"])
                run["frames"][-1]["joint_results"]["points"][0]["hydraulic"][
                    "source"
                ] = "soil"
                with self.assertRaisesRegex(ValueError, "source"):
                    review.build(run)

    def test_transfer_modes_preserve_preload_and_policy_code(self):
        for policy, code in [("transfer_force", 0), ("transfer_force_face_mean", 2)]:
            mesh, ground, case = shear_fixture()
            case["joint_system"]["joints"][0]["birth_policy"] = policy
            d = self.folder / policy
            run, _, _ = run_case(SOLVER, d, mesh, ground, case)
            result = review.build(run, mesh)
            for f in result["frames"][1:]:
                for v in f["values"]:
                    self.assertEqual(v["policy"], policy)
                    self.assertAlmostEqual(v["initialShear"], 12.0, places=7)
                    self.assertAlmostEqual(v["initialPressure"], 100.0, places=7)
            joint_birth_io.export(d / "mesh.json", d / "run.json", d / "vtu")
            fields = meshio.read(d / "vtu/joints-001.vtu").point_data
            np.testing.assert_array_equal(fields["birth_policy_code"], [code] * 32)
            self.assertEqual(
                read(d / "vtu/joint-birth-fields.json")["birth_policy_codes"][
                    str(code)
                ],
                policy,
            )
            run["frames"][-1]["state"]["joints"]["points"][0]["birth"][
                "elastic_offset_m"
            ][2] += 1e-3
            with self.assertRaisesRegex(ValueError, "birth reference"):
                review.build(run)


if __name__ == "__main__":
    unittest.main()
