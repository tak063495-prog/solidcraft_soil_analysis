import csv
import hashlib
import io
import json
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import stage_stress as stress


class CamClay(unittest.TestCase):
    def setUp(self):
        self.row = [13, 100.0, 140.0, 15.0, 115.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.3]
        self.model = {"critical_state_m": 1.4}
        self.state = {
            stress.PC: 200.0,
            stress.PLASTIC: [0.1, -0.03, 0.04, 0.2, 0.3, 0.4],
        }
        self.data = {
            "legacy": False,
            "points": [
                [3, 1, 0, 2, 0.0, 0.0, 0.0, 1.0],
                [7, 2, 0, 2, 0.0, 0.0, 1.0, 1.0],
            ],
            "frames": [
                {"name": "</script>", "kind": "initial", "values": [[12], self.row]},
                {"name": "dig", "kind": "death", "values": [[12], None]},
            ],
        }
        self.run = {
            "ground": {
                "materials": [
                    {"id": 12, "name": "mcc", "mohr_coulomb": {}},
                    {"id": 13, "name": "Mohr-Coulomb", "mcc": self.model},
                ]
            },
            "frames": [{"state": {"material_states": [{}] * 7 + [self.state]}}] * 2,
        }
        self.vtu = {
            "integration_point_id": np.array([1, 3, 7]),
            "material_model": np.array([1, 1, 0]),
            stress.PC: np.array([np.nan, np.nan, 200.0]),
            stress.PLASTIC: np.array(
                [[0.0] * 6, [0.0] * 6, self.state[stress.PLASTIC]]
            ),
        }

    def compute(self):
        return stress.mcc_state(self.row, self.model, self.state)

    def history(self):
        with patch.object(
            stress.meshio, "read", return_value=SimpleNamespace(point_data=self.vtu)
        ):
            return stress.mcc_history(self.data, self.run, Path("."))

    def test_apex_and_trace_with_shear(self):
        result = self.compute()
        self.assertAlmostEqual(result[5], 0.0)
        self.assertAlmostEqual(result[6], 0.11)
        self.row[2] = 0.0
        self.assertAlmostEqual(self.compute()[5], -0.25)
        self.row[1] = 200.0
        self.assertAlmostEqual(self.compute()[5], 0.0)

    def test_admissibility(self):
        for i, x in [(1, 0.0), (1, -3.0), (2, 141.0), (2, float("nan")), (10, 0.0)]:
            with self.subTest(i=i, x=x), self.assertRaises(ValueError):
                stress.mcc_state(
                    self.row[:i] + [x] + self.row[i + 1 :], self.model, self.state
                )
        for bad in (0.0, float("inf"), -1.0):
            with self.assertRaises(ValueError):
                stress.mcc_state(self.row, {"critical_state_m": bad}, self.state)
            with self.assertRaises(ValueError):
                stress.mcc_state(self.row, self.model, {**self.state, stress.PC: bad})

    def test_non_mcc_and_inactive_points_are_never_backfilled(self):
        model = self.history()
        self.assertEqual(model["points"], self.data["points"][1:])
        self.assertEqual(model["frames"][1]["values"], [None])
        product = stress.files(model)
        self.assertNotIn(b'"</script>"', product["index.html"])
        header, active, empty = csv.reader(io.StringIO(product["stress.csv"].decode()))
        self.assertEqual([active[1], empty[1]], ["7", "7"])
        self.assertEqual(empty[9:], ["0"] + [""] * 9)
        self.assertEqual(len(active), len(header))

    def test_only_legacy_mesh_is_rejected(self):
        self.data["legacy"] = True
        with self.assertRaisesRegex(ValueError, "integration-point VTUs"):
            self.history()

    def test_no_active_mcc_is_rejected(self):
        self.data["frames"][0]["values"][1] = None
        with self.assertRaisesRegex(ValueError, "no active"):
            self.history()

    def test_state_and_material_agree(self):
        self.row[0] = 12
        with self.assertRaisesRegex(ValueError, "inconsistent MCC"):
            self.history()
        self.row[0] = 13
        self.run["ground"]["materials"].append({"id": 13})
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.history()

    def test_rejects_mismatched_vtu(self):
        for field in ("material_model", stress.PC, stress.PLASTIC):
            values = self.vtu[field]
            self.vtu[field] = values + 1
            with (
                self.subTest(field=field),
                self.assertRaisesRegex(ValueError, "mismatch"),
            ):
                self.history()
            self.vtu[field] = values

    def test_retained_cad_cycle(self):
        audit = json.loads((HERE / "audit.json").read_bytes())
        html = (ROOT / "docs/stage-mcc.html").read_bytes()
        self.assertEqual(hashlib.sha256(html).hexdigest(), audit["sample_sha256"])
        payload = json.loads(
            html.decode()
            .split('<script id="data" type="application/json">')[1]
            .split("</script>")[0]
        )
        self.assertEqual(stress.files(payload)["index.html"], html)
        self.assertEqual(payload["source"], audit["result_sha256"])
        self.assertEqual(len(payload["points"]), 648)
        self.assertEqual(payload["region"], 1)
        self.assertEqual(
            [r["near_yield"] for r in audit["frames"]], [0, 0, 0, 15, 60, 0, 0]
        )
        self.assertEqual(
            [r["above_initial_pc"] for r in audit["frames"]], [0, 0, 0, 15, 60, 60, 60]
        )
        self.assertLess(max(audit["maximum_absolute_errors"].values()), 1e-11)
        self.assertAlmostEqual(audit["frames"][4]["maximum_pc_kpa"], 220.450977767877)
        self.assertEqual(audit["frames"][4]["first_peak_id"], 60)
