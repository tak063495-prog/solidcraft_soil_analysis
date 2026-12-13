import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import export_joint_review as review


def fixture(wet=True):
    tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    joint = {
        "id": "J",
        "material": {"friction_coefficient": 0.4, "normal_stiffness_kpa_m": 1.0e6},
    }
    if wet:
        joint["water"] = {"kind": "continuous"}
    system = {"joints": [joint], "geometric_tolerance_m": 1e-10}
    point = {
        "joint_id": "J",
        "face_index": 1,
        "position_m": [0.25, 0.25, 0.0],
        "normal": [0.0, 0.0, 1.0],
        "nodes_a": [0, 1, 2],
        "nodes_b": [3, 4, 5],
        "shape": [0.5, 0.25, 0.25],
        "owner_a": 0,
        "owner_b": 1,
        "weight_m2": 0.5,
    }
    report = {
        "index": 0,
        "active": True,
        "opening_m": 0.0,
        "normal_pressure_kpa": 10.0,
        "gap_m": -1.0e-5,
        "shear_traction_kpa": [0.0, 4.0, 0.0],
    }
    if wet:
        report["hydraulic"] = {
            "physical_pore_pressure_kpa": 3.0,
            "effective_contact_pressure_kpa": 10.0,
            "total_normal_pressure_kpa": 13.0,
            "friction_limit_kpa": 4.0,
            "source": "continuous",
        }
    sample = {
        "jump_m": [0.0, 0.001, -1.0e-5],
        "traction_kpa": [0.0, 4.0, -10.0],
        "status": "slip",
        "normal": [0.0, 0.0, 1.0],
        "accumulated_plastic_slip_m": 0.002,
    }
    frame = {
        "name": "initial_equilibrated",
        "relative_force_residual": 1.0e-12,
        "joint_results": {"points": [report]},
        "state": {
            "active_elements": [True, True],
            "displacement_m": [[0.0, 0.0, 0.0]] * 3 + [[0.0, 0.001, -1.0e-5]] * 3,
            "joints": {"points": [sample]},
        },
    }
    run = {
        "schema": "soil-fem-stage-result/" + ("13" if wet else "9"),
        "complete": True,
        "provenance": {"mesh_sha256": "a" * 64},
        "joint_integration_points": [point],
        "frames": [frame],
        "case": {"joint_system": system, "stages": []},
    }
    return run, {"nodes": tri + tri, "tetrahedra": [[], []]}


def with_energy():
    run, mesh = fixture()
    run["case"]["joint_system"]["joints"][0]["material"][
        "tangential_stiffness_kpa_m"
    ] = 2e5
    frame = run["frames"][0]
    state = frame["state"]["joints"]["points"][0]
    state.update(
        plastic_dissipation_kpa_m=0.002,
        numerical_dissipation_kpa_m=0.001,
        endpoint_work_kpa_m=0.00309,
    )
    report = frame["joint_results"]
    report["points"][0]["elastic_energy_kpa_m"] = 0.00009
    report.update(
        elastic_energy_kn_m=0.000045,
        plastic_dissipation_kn_m=0.001,
        numerical_dissipation_kn_m=0.0005,
        endpoint_work_kn_m=0.001545,
    )
    return run, mesh


class JointEnergyTest(unittest.TestCase):
    def test_joules_per_square_metre_and_legacy_input(self):
        self.assertFalse(review.build(*fixture())["energy"])
        data = review.build(*with_energy())
        self.assertTrue(data["energy"])
        value = data["frames"][0]["values"][0]
        for key, expected in (
            ("plastic", 2),
            ("numerical", 1),
            ("work", 3.09),
            ("elastic", 0.09),
            ("installed", 0),
        ):
            self.assertAlmostEqual(value[key], expected)

    def test_invalid_densities_and_totals(self):
        run, mesh = with_energy()
        frame = run["frames"][0]
        state = frame["state"]["joints"]["points"][0]
        report = frame["joint_results"]
        for record, key, wrong in [
            (state, "plastic_dissipation_kpa_m", -1),
            (state, "numerical_dissipation_kpa_m", float("nan")),
            (state, "endpoint_work_kpa_m", 0),
            (report["points"][0], "elastic_energy_kpa_m", 0.009),
            (report, "numerical_dissipation_kn_m", 0),
            (report, "plastic_dissipation_kn_m", None),
        ]:
            with (
                self.subTest(key=key),
                patch.dict(record, {key: wrong}),
                self.assertRaises(ValueError),
            ):
                review.build(run, mesh)

    def test_no_archive_contribution(self):
        run, mesh = with_energy()
        frame = run["frames"][0]
        report = frame["joint_results"]
        report["points"][0]["active"] = False
        frame["state"]["active_elements"][0] = False
        with self.assertRaisesRegex(ValueError, "integrated"):
            review.build(run, mesh)
        for k in review.ENERGIES.values():
            report[k + "_kn_m"] = 0.0
        self.assertEqual(
            review.build(run, mesh)["frames"][0]["values"], [{"status": "inactive"}]
        )

    def test_same_generation_cannot_lose_accumulated_work(self):
        run, mesh = with_energy()
        next_frame = copy.deepcopy(run["frames"][0])
        next_frame["name"] = "next"
        state = next_frame["state"]["joints"]["points"][0]
        state.update(plastic_dissipation_kpa_m=0.001, numerical_dissipation_kpa_m=0.002)
        next_frame["joint_results"].update(
            plastic_dissipation_kn_m=0.0005, numerical_dissipation_kn_m=0.001
        )
        run["frames"].append(next_frame)
        run["case"]["stages"].append({"name": "next"})
        with self.assertRaisesRegex(ValueError, "decreasing"):
            review.build(run, mesh)

    def test_preload_and_new_generation_accept_signed_unloading(self):
        state = {
            "birth": {"initial_energy_kpa_m": 0.005},
            "plastic_dissipation_kpa_m": 0.0,
            "numerical_dissipation_kpa_m": 0.001,
            "endpoint_work_kpa_m": -0.004,
        }
        values = review.energies(
            state,
            {"elastic_energy_kpa_m": 0},
            {"normal_stiffness_kpa_m": 1e6, "tangential_stiffness_kpa_m": 2e5},
            {
                "pressure": 0,
                "shear": 0,
                "initialPressure": 100,
                "initialShear": 0,
                "generation": 2,
            },
            {"plastic": 10.0, "numerical": 10.0, "generation": 1},
        )
        self.assertEqual((values["installed"], values["work"]), (5, -4))


class JointReviewTest(unittest.TestCase):
    def test_wet_dry_and_units(self):
        for wet in (True, False):
            run, mesh = fixture(wet)
            data = review.build(run, mesh)
            self.assertEqual(data["faces"][0]["outline"], mesh["nodes"][:3])
            self.assertEqual(data["points"][0]["weight"], 0.5)
            v = data["frames"][0]["values"][0]
            self.assertEqual(
                [v[k] for k in ("pressure", "shear", "gap", "slip")], [10, 4, -0.01, 2]
            )
            if wet:
                self.assertEqual(
                    [v[k] for k in ("water", "total", "limit")], [3, 13, 4]
                )
            else:
                self.assertTrue({"water", "total", "limit"}.isdisjoint(v))

    def test_archived_point_excluded(self):
        run, _ = fixture()
        frame = copy.deepcopy(run["frames"][0])
        frame["joint_results"]["points"][0]["active"] = False
        frame["state"]["active_elements"][0] = False
        frame["name"] = "excavated"
        run["case"]["stages"].append({"name": frame["name"]})
        run["frames"].append(frame)
        data = review.build(run)
        self.assertEqual(data["frames"][1]["values"], [{"status": "inactive"}])
        self.assertEqual(data["faces"], [])

    def test_bad_result_fails_before_writing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.json"
            out = path.with_suffix(".html")
            for key, value in [
                ("complete", False),
                ("schema", "wrong"),
                ("frames", []),
                ("joint_integration_points", []),
            ]:
                run, _ = fixture()
                run[key] = value
                path.write_text(json.dumps(run))
                with self.subTest(key=key), self.assertRaises(ValueError):
                    review.export(path, out)
                self.assertFalse(out.exists())

    def test_mismatched_face_or_displacement(self):
        for key, value in [
            ("nodes_a", [0, 1, -1]),
            ("nodes_b", [0, 1, 2]),
            ("owner_b", 2),
            ("shape", [0.5, 0.25, 0.15]),
            ("position_m", [0.3, 0.25, 0.0]),
            ("normal", [1.0, 0.0, 0.0]),
            ("weight_m2", 0.0),
        ]:
            run, mesh = fixture()
            run["joint_integration_points"][0][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                review.build(run, mesh)

    def test_invalid_report(self):
        for key, value in [
            ("index", 1),
            ("active", 1),
            ("gap_m", -2.0e-5),
            ("normal_pressure_kpa", 1.0),
            ("opening_m", 0.02),
            ("shear_traction_kpa", [4.0, 0.0, 0.0]),
            ("physical_pore_pressure_kpa", float("nan")),
            ("friction_limit_kpa", 3.0),
            ("total_normal_pressure_kpa", 10.0),
            ("source", "unknown"),
        ]:
            run, _ = fixture()
            r = run["frames"][0]["joint_results"]["points"][0]
            target = r if key in r else r["hydraulic"]
            target[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                review.build(run)

    def test_mismatched_mesh_hash(self):
        def fake(args, check):
            self.assertTrue(check)
            self.assertEqual(args[1], "mesh-identity")
            args[3].write_text(
                json.dumps(
                    {"schema": "soil-fem-mesh-identity/1", "mesh_sha256": "b" * 64}
                )
            )

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(review.subprocess, "run", side_effect=fake),
        ):
            path = Path(tmp) / "mesh.json"
            path.write_text("{}")
            with self.assertRaisesRegex(ValueError, "do not match"):
                review.checked_mesh(path, Path("solver"), "a" * 64)

    def test_shipped_example_and_template_are_aligned(self):
        path = Path(__file__).resolve().parents[1] / "docs/joint-review-cycle.html"
        page = path.read_text(encoding="utf8")
        prefix, suffix = review.TEMPLATE.read_text(encoding="utf8").split(
            "__JOINT_RESULT__"
        )
        self.assertTrue(page.startswith(prefix) and page.endswith(suffix))
        data = json.loads(page[len(prefix) : -len(suffix)])
        self.assertEqual(len(data["faces"]), 2)
        self.assertTrue(data["energy"])
        totals = [
            sum(
                p["weight"] * v["plastic"]
                for p, v in zip(data["points"], f["values"], strict=True)
            )
            for f in data["frames"]
        ]
        self.assertAlmostEqual(totals[1], 5.422348, places=6)
        self.assertEqual(totals[1], totals[2])
        self.assertAlmostEqual(totals[3] - totals[2], 1.597777, places=6)
        self.assertAlmostEqual(totals[-1], 72.716692, places=6)
        self.assertEqual(len(data["points"]), 32)
        self.assertEqual(len(data["frames"]), 7)
        self.assertEqual(
            [f["name"] for f in data["frames"]],
            [
                "initial_equilibrated",
                "shear",
                "open",
                "recontact",
                "reverse",
                "reload",
                "return",
            ],
        )
        self.assertAlmostEqual(sum(p["weight"] for p in data["points"]), 1.0, places=12)
        self.assertEqual({p["status"] for p in data["frames"][2]["values"]}, {"open"})
        for frame in data["frames"]:
            self.assertEqual(len(frame["values"]), 32)
            for point in frame["values"]:
                self.assertAlmostEqual(
                    point["pressure"] + point["water"], point["total"], places=11
                )

    def test_plain_text_labels_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            run, _ = fixture()
            label = "閉鎖</script><b>test</b>&"
            run["frames"][0]["name"] = label
            path = Path(tmp) / "data.json"
            out = path.with_suffix(".html")
            path.write_text(json.dumps(run))
            self.assertEqual(review.export(path, out), (1, 1))
            html = out.read_text(encoding="utf8")
            self.assertNotIn("<b>test</b>", html)
            data = json.loads(
                html.split('id="source" type="application/json">')[1].split(
                    "</script>"
                )[0]
            )
            self.assertEqual(data["frames"][0]["name"], label)
            self.assertNotIn("innerHTML", html)
            with self.assertRaises(FileExistsError):
                review.export(path, out)
            self.assertEqual(html, out.read_text(encoding="utf8"))


if __name__ == "__main__":
    unittest.main()
