"""Match each displayed nodal displacement to its mesh, stage and replay."""

import json
import math
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from scripts.check_trial import verify_displacements
from scripts.trial_pack import nodal_fields


class Displacements(unittest.TestCase):
    def setUp(self):
        self.mesh = {"nodes": [[0, 0, 0], [0, 0, 1]]}
        self.u = [[[0, 0, 0], [0, 0, -0.001]], [[0, 0, 0], [0.003, 0, -0.004]]]
        self.data = {
            "complete": True,
            "reference_displacement_m": deepcopy(self.u[0]),
            "frames": [
                {"name": str(i), "state": {"displacement_m": v}}
                for i, v in enumerate(self.u)
            ],
        }
        self.frames = [
            {
                "name": str(i),
                "frame_index": i,
                "active_nodes": 2,
                "max_total_norm_node": 1,
                "max_total_norm_mm": size,
                "min_total_z_node": 1,
                "min_total_z_mm": z,
            }
            for i, (size, z) in enumerate([(1, -1), (5, -4)])
        ]

    def test_complete_series_only(self):
        self.assertEqual(nodal_fields(self.data, self.frames, self.mesh), self.u)
        for change in (
            {"complete": False},
            {"reference_displacement_m": self.u[1]},
            {"frames": self.data["frames"][:1]},
        ):
            with self.assertRaises(ValueError):
                nodal_fields({**self.data, **change}, self.frames, self.mesh)

    def test_wrong_stage_or_peak(self):
        for name, value in (
            ("name", "0"),
            ("frame_index", 0),
            ("active_nodes", 3),
            ("max_total_norm_mm", 4),
            ("min_total_z_mm", -3),
            ("min_total_z_node", 0),
            ("max_total_norm_node", 2),
        ):
            row = {**self.frames[1], name: value}
            with self.subTest(name=name), self.assertRaises(ValueError):
                nodal_fields(self.data, [self.frames[0], row], self.mesh)

    def test_invalid_vectors(self):
        for v in (
            [0, 0],
            [0, 0, 0, 0],
            [False, 0, 0],
            [math.inf, 0, 0],
            [0, 0, math.nan],
        ):
            self.u[1][0] = v
            with self.assertRaises(ValueError):
                nodal_fields(self.data, self.frames, self.mesh)
        self.u[1].pop(0)
        with self.assertRaises(ValueError):
            nodal_fields(self.data, self.frames, self.mesh)

    def test_non_extreme_component_altered_in_page(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            (folder / "demo").mkdir()
            (folder / "demo" / "mesh.json").write_text(
                json.dumps(self.mesh), encoding="utf8"
            )
            result = json.dumps(self.data).encode()
            row = {
                "id": "demo",
                "frames": self.frames,
                "displacements_m": deepcopy(self.u),
            }
            verify_displacements(folder, row, result)
            row["displacements_m"][1][0][0] = 1e-6
            with self.assertRaisesRegex(ValueError, "different stage displacement"):
                verify_displacements(folder, row, result)
