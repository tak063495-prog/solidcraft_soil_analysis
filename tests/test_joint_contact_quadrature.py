"""Tri6 active contact points and independent water loads on the seven-stage column."""

import copy
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import compare_joint_runs as compare
from joint_reference import System, contact_rule
from joint_water_reference import Water
from verify_joint_birth import run_case
from verify_joint_water import audit

BINARY = (
    ROOT / "target/release" / ("soil-fem-3d.exe" if os.name == "nt" else "soil-fem-3d")
)


def model():
    return [
        json.loads((ROOT / "examples" / (name + ".json")).read_bytes())
        for name in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]


class JointContactQuadrature(unittest.TestCase):
    def test_independent_surface_moments_and_water_forces(self):
        mesh, ground, case = model()
        baseline = Water(mesh, ground, case)
        active = np.ones(len(mesh["tetrahedra"]), dtype=bool)
        original = baseline.hydrostatic(active, 1.3)
        for kind, q in [("duffy", 4), ("symmetric", 4), ("duffy", 8), ("symmetric", 6)]:
            with self.subTest(kind=kind, order=q):
                case["joint_system"]["contact_quadrature"] = {"kind": kind, "order": q}
                water = Water(mesh, ground, case)
                data = water.hydrostatic(active, 1.3)
                np.testing.assert_array_equal(original["load"], data["load"])
                self.assertGreater(np.linalg.norm(data["load"]), 0)
                pts = water.contact.points
                if (kind, q) == ("duffy", 4):
                    self.assertEqual(pts, baseline.contact.points)
                self.assertEqual(len(pts), (6 if kind == "symmetric" else 2) * q * q)
                self.assertEqual(len(data["pressure"]), len(pts))
                xyz = np.array([p["position_m"] for p in pts])
                weights = np.array([p["weight_m2"] for p in pts])
                self.assertTrue((weights > 0).all())
                x, y, z = xyz.T
                np.testing.assert_allclose(z, 0.5, rtol=0, atol=1e-13)
                for i in range(8):
                    for j in range(8 - i):
                        self.assertAlmostEqual(
                            weights @ (x**i * y**j), 1 / ((i + 1) * (j + 1)), places=13
                        )

    def test_malformed_rule_and_reordered_points_are_rejected(self):
        mesh, _, case = model()
        cfg = case["joint_system"]
        for spec in [
            {"kind": "symmetric", "order": 3},
            {"kind": "duffy", "order": 25},
            {"kind": "symmetric", "order": 4.0},
            {"kind": "other", "order": 4},
            {"kind": "duffy", "order": 4, "ignore": True},
        ]:
            with self.assertRaises(AssertionError):
                contact_rule(np.zeros((6, 3)), spec)
        cfg["contact_quadrature"] = {"kind": "symmetric", "order": 4}
        layout = copy.deepcopy(System(mesh, cfg).points)
        layout[0], layout[16] = layout[16], layout[0]
        with self.assertRaises(AssertionError):
            System(mesh, cfg, layout)

    def test_inactive_points_do_not_contribute_archived_history(self):
        states = [{}, {}]
        values = [{"status": "tied"}, {"status": "inactive"}]
        totals = compare.integrate([0, 1], [{}, {}], values, states)
        self.assertEqual(totals["active_m2"], 0)
        self.assertIsNone(totals["signed_m3"])
        self.assertIsNone(totals["pressure_integral_kn"])
        self.assertIsNone(compare.distance(np.ones(3), np.zeros(3))["relative"])

    def test_area_weights_apply_before_signed_cancellation(self):
        points = [{"weight": 0.25}, {"weight": 0.75}]
        values = [
            {"status": "slip", "pressure": 8.0},
            {"status": "open", "pressure": 0.0},
        ]
        states = [
            dict(
                plastic_slip_m=[x, 0, 0],
                accumulated_plastic_slip_m=abs(x),
                plastic_dissipation_kpa_m=abs(x) * 2,
            )
            for x in (3, -1)
        ]
        totals = compare.integrate([0, 1], points, values, states)
        self.assertEqual(totals["active_m2"], 1.0)
        self.assertEqual(totals["open_m2"], 0.75)
        self.assertEqual(totals["signed_m3"], [0.0, 0.0, 0.0])
        self.assertEqual(totals["mean_pressure_kpa"], 2.0)
        self.assertEqual(totals["dissipation_kn_m"], 3.0)
        self.assertEqual(totals["accumulated_m3"], 1.5)


class WetComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = tempfile.TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.root = Path(scratch.name)
        mesh, ground, case = model()
        cls.mesh = mesh
        cls.paths = []
        for name in ("legacy", "symmetric"):
            folder = cls.root / name
            if name == "symmetric":
                case["joint_system"]["contact_quadrature"] = {
                    "kind": "symmetric",
                    "order": 4,
                }
            run_case(BINARY, folder, mesh, ground, case)
            cls.paths.append(folder / "run.json")
        cls.mesh_path = cls.root / "legacy" / "mesh.json"

    def test_wet_symmetric_stages(self):
        result = compare.read(self.paths[1])[0]
        self.assertEqual(len(result["joint_integration_points"]), 96)
        self.assertEqual(len(result["frames"]), 7)
        report = audit(self.mesh, result["ground"], result)
        self.assertTrue(report["passed"])
        self.assertEqual(len(report["frames"]), 7)

    def test_pressure_trace_through_opening_and_hydrostatic_reset(self):
        mesh, ground, _ = model()
        case = json.loads(
            (ROOT / "examples/stages-joint-water-reset.json").read_bytes()
        )
        result, _, _ = run_case(BINARY, self.root / "reset", mesh, ground, case)
        summary = compare.extract(result, mesh)
        self.assertEqual(summary["points"], 864)
        self.assertEqual(len(summary["frames"]), 9)
        xyz = np.array([p["position_m"] for p in result["joint_integration_points"]])
        expected = 20 + 1.6 * xyz[:, 0] - xyz[:, 1]
        for frame, row in zip(
            result["frames"][1:-1], summary["frames"][1:-1], strict=True
        ):
            water = frame["state"]["joint_water"]
            np.testing.assert_allclose(
                water["physical_pressure_kpa"], expected, rtol=0, atol=1e-8
            )
            metrics = row["metrics"][0]
            np.testing.assert_allclose(
                metrics["water_force_a_kn"], [0, 0, -20.3], rtol=0, atol=1e-9
            )
            if row["name"] in ("open", "reload"):
                self.assertAlmostEqual(metrics["open_m2"], 1)
                self.assertAlmostEqual(metrics["mean_total_kpa"], 20.3)
                self.assertEqual(metrics["mean_pressure_kpa"], 0)
        final = summary["frames"][-1]["metrics"][0]
        self.assertAlmostEqual(final["mean_water_kpa"], 5)
        self.assertGreater(final["slip_m2"], 0)
        self.assertGreater(final["stick_m2"], 0)
        self.assertTrue(audit(mesh, result["ground"], result)["passed"])

    def test_stage_comparison_in_both_directions(self):
        forward = compare.compare(self.mesh_path, BINARY, self.paths)
        reverse = compare.compare(self.mesh_path, BINARY, self.paths[::-1])
        ref, item = forward["runs"]
        self.assertEqual((ref["points"], item["points"]), (32, 96))
        self.assertTrue(ref["default_rule"])
        self.assertFalse(item["default_rule"])
        self.assertTrue(item["same_schedule"])
        self.assertEqual(ref["signed_integral_m3"][0]["norm"], 0)
        delta = item["signed_integral_m3"][0]
        self.assertGreater(delta["norm"], 0)
        self.assertEqual(
            delta["norm"], reverse["runs"][1]["signed_integral_m3"][0]["norm"]
        )
        self.assertNotEqual(
            delta["reference_norm"],
            reverse["runs"][1]["signed_integral_m3"][0]["reference_norm"],
        )
        self.assertGreater(
            max(f["max_displacement_difference_m"] for f in item["frames"]), 0
        )
        self.assertAlmostEqual(item["frames"][2]["metrics"][0]["open_m2"], 1.0)
        self.assertTrue(item["same_water_forces"])
        for frame in item["frames"]:
            self.assertEqual(frame["max_water_force_difference_kn"], 0)
            seam = frame["metrics"][0]
            self.assertAlmostEqual(seam["mean_water_kpa"], 2.5)
            self.assertAlmostEqual(
                seam["mean_total_kpa"], seam["mean_pressure_kpa"] + 2.5
            )
            np.testing.assert_allclose(
                seam["water_force_a_kn"], [0, 0, -2.5], atol=1e-12
            )
        item["filename"] = "</script><b>bad</b>"
        for suffix in (".html", ".json"):
            output = self.root / ("report" + suffix)
            compare.export(forward, output)
            if suffix == ".json":
                self.assertEqual(compare.read(output)[0], forward)
            else:
                doc = output.read_text(encoding="utf-8")
                self.assertNotIn(item["filename"], doc)
                payload = doc.split('id="data">')[1].split("</script>")[0]
                self.assertEqual(json.loads(payload), forward)
            with self.assertRaises(FileExistsError):
                compare.export(forward, output)

    def test_water_field_reassembly_and_pressure_samples(self):
        for field, error in (
            ("sample", "pressure sample"),
            ("face", "assembly"),
            ("node", "assembly"),
            ("report", "water report"),
        ):
            with self.subTest(field=field):
                data = compare.read(self.paths[1])[0]
                frame = data["frames"][1]
                water = frame["state"]["joint_water"]
                if field == "sample":
                    water["physical_pressure_kpa"][0] += 1
                elif field == "face":
                    water["face_nodal_force_a_kn"][0][0][2] += 1
                else:
                    water["nodal_load_kn"][0] += 1
                if field != "report":
                    frame["joint_results"]["water"] = copy.deepcopy(water)
                with self.assertRaisesRegex(ValueError, error):
                    compare.extract(data, self.mesh)

    def test_reject_mixed_inputs_and_duplicate_rule(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            compare.compare(self.mesh_path, BINARY, [self.paths[0]] * 2)
        alternate = self.root / "different.json"
        data = compare.read(self.paths[1])[0]
        data["case"]["joint_system"]["maximum_increment_m"] *= 0.5
        alternate.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "inputs differ"):
            compare.compare(self.mesh_path, BINARY, [self.paths[0], alternate])
        data = compare.read(self.paths[1])[0]
        data["case"]["joint_system"]["contact_quadrature"]["order"] = 5
        with self.assertRaises(AssertionError):
            compare.extract(data, self.mesh)

    def test_trial_changes_are_disclosed(self):
        data = compare.read(self.paths[1])[0]
        history = compare.schedule(data)
        data["attempts"][0]["accepted"] = not data["attempts"][0]["accepted"]
        self.assertNotEqual(history, compare.schedule(data))
        data["attempts"][0]["progress_to"] = float("nan")
        with self.assertRaises(ValueError):
            compare.schedule(data)


if __name__ == "__main__":
    unittest.main()
