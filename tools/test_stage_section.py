"""Contract checks for the portable stage cross-section exporter."""

import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import export_stage_section as section


def fixture():
    mesh = dict(
        axis="z_up",
        units="m-kN-kPa",
        nodes=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        tetrahedra=[[0, 1, 2, 3]],
        region_ids=[12],
        material_ids=[1],
    )
    point = dict(
        effective_stress_compression_positive_kpa=[3, 6, 9, 1, 2, 3],
        plastic_strain_compression_positive=[0] * 6,
        void_ratio=0.5,
    )
    s = dict(
        stage_index=0,
        stage_progress=1,
        active_elements=[True],
        displacement_m=[[0.001, 0.003, -0.005]] * 4,
        material_states=[point],
    )
    f = dict(
        name="initial",
        state=s,
        relative_force_residual=1e-12,
        monitors=[],
        maximum_normalized_yield=0.0,
    )
    end = copy.deepcopy(f)
    end["name"] = "loading"
    end["state"].update(stage_index=1, displacement_m=[[0.002, 0.004, -0.01]] * 4)
    run = dict(
        schema="soil-fem-stage-result/1",
        complete=True,
        provenance=dict(mesh_sha256="0" * 64, solver_binary_sha256="1" * 64),
        frames=[f, end],
        last_committed=copy.deepcopy(end["state"]),
        reference_displacement_m=s["displacement_m"],
        case=dict(stages=[dict(name=end["name"], kind="boundary")]),
    )
    return mesh, run


class Section(unittest.TestCase):
    def setUp(self):
        self.mesh, self.run = fixture()

    def model(self):
        return section.build(self.mesh, self.run, "2" * 64)

    def test_reference_and_seed(self):
        a, b = self.model()["frames"]
        self.assertEqual(a["total"][0], [1.0, 3.0, -5.0])
        self.assertEqual(a["u"][0], [0.0, 0.0, 0.0])
        self.assertEqual(a["increment"][0], [0.0, 0.0, 0.0])
        self.assertEqual(b["u"][0], [1.0, 1.0, -5.0])
        self.assertEqual(b["increment"][0], [1.0, 1.0, -5.0])
        self.assertEqual(b["cells"], [[1, 12, 6.0, 9.0, 0.5]])

    def test_weighted_stress(self):
        self.run["integration_points"] = [
            dict(element_index=0, weight_m3=v, position_m=[0.2, 0.1, 0.3])
            for v in [0.01, 0.03]
        ]
        for f in self.run["frames"]:
            f["state"]["material_states"].append(
                dict(
                    f["state"]["material_states"][0],
                    effective_stress_compression_positive_kpa=[6, 12, 18, 0, 0, 0],
                )
            )
        self.run["last_committed"] = copy.deepcopy(self.run["frames"][-1]["state"])
        self.assertAlmostEqual(self.model()["frames"][1]["cells"][0][2], 10.5)

    def test_inactive_members_absent(self):
        self.mesh.update(
            region_ids=[1, 2],
            material_ids=[1, 2],
            tetrahedra=[[0, 1, 2, 3], [1, 2, 3, 4]],
        )
        self.mesh["nodes"].append([1.0, 1.0, 1.0])
        self.run["reference_displacement_m"] = self.run["reference_displacement_m"] + [
            [0, 0, 0]
        ]
        for f in self.run["frames"]:
            s = f["state"]
            s["displacement_m"].append([0.0, 0.0, 0.0])
            s["material_states"].append(copy.deepcopy(s["material_states"][0]))
            s["active_elements"].append(False)
        self.run["last_committed"] = copy.deepcopy(s)
        row = self.model()["frames"][1]
        self.assertEqual(row["active"], 1)
        self.assertIsNone(row["cells"][1])
        self.assertIsNone(row["total"][4])

    def test_nonfinite(self):
        self.run["frames"][0]["state"]["material_states"][0]["void_ratio"] = float(
            "nan"
        )
        with self.assertRaises(ValueError):
            self.model()

    def test_schema_and_incomplete(self):
        for changes in [
            dict(schema="soil-fem-mixed-mcc-stage-result/1"),
            dict(complete=False),
            dict(failure_reason="cutback"),
            dict(last_committed={}),
        ]:
            with self.subTest(change=changes), self.assertRaises(ValueError):
                section.build(self.mesh, dict(self.run, **changes), "2" * 64)

    def test_frame_order(self):
        self.run["case"]["stages"][0]["name"] = "different"
        with self.assertRaisesRegex(ValueError, "stage identity"):
            self.model()

    def test_curved_tet10_and_collapse(self):
        xyz = np.array(self.mesh["nodes"])
        self.mesh["nodes"].extend(
            [((xyz[a] + xyz[b]) / 2).tolist() for a, b in section.EDGES]
        )
        self.mesh["tetrahedra10"] = [list(range(10))]
        section.geometry(self.mesh)
        self.mesh["nodes"][-1][0] += 0.01
        with self.assertRaisesRegex(ValueError, "curved"):
            section.geometry(self.mesh)
        self.mesh["nodes"][3] = [0.1, 0.1, 0.0]
        with self.assertRaisesRegex(ValueError, "degenerate"):
            section.geometry(self.mesh)

    def test_name_escaping(self):
        text = '</script><script>throw "invalid"</script>'
        self.run["frames"][0]["name"] = text
        output = section.render(self.model())
        self.assertNotIn(text, output)
        body = output.split('<script id="data" type="application/json">')[1].split(
            "</script>"
        )[0]
        self.assertEqual(json.loads(body)["frames"][0]["name"], text)

    def test_mesh_identity_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "section.html"
            src = root / "result.json"
            src.write_text(json.dumps(self.run))
            mesh, solver = root / "mesh.json", root / "solver"
            with patch.object(
                section, "checked_mesh", side_effect=ValueError("mesh mismatch")
            ) as check:
                with self.assertRaisesRegex(ValueError, "mesh mismatch"):
                    section.export(mesh, src, target, solver)
                check.assert_called_once_with(mesh, solver, "0" * 64)
                self.assertFalse(target.exists())
            target.write_text("keep")
            with (
                patch.object(section, "checked_mesh", return_value=self.mesh),
                self.assertRaises(FileExistsError),
            ):
                section.export(mesh, src, target, solver)
            self.assertEqual(target.read_text(), "keep")


if __name__ == "__main__":
    unittest.main()
