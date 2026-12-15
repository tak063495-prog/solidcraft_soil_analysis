"""Check point identity, state, weights, units and solver alignment for 03–05."""

import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import trial_joint as joint


def point(n):
    x = (n % 16 + 1) / 17
    return {
        "joint": "Seam",
        "face": int(n >= 16),
        "xyz": [x, 0.99 if n < 16 else 0.01, 0.5],
        "weight": 1 / 32,
        "owners": [3, 7] if n < 16 else [4, 6],
    }


def contact():
    return {
        "status": "slip",
        "source": "continuous",
        "pressure": 90,
        "water": 2.5,
        "total": 92.5,
        "opening": 0,
        "gap": -0.09,
        "shear": 27,
        "limit": 27,
        "slip": 0.2,
    }


def fixture():
    points = [point(n) for n in range(32)]
    points[0]["weight"] /= 2
    points[1]["weight"] *= 1.5
    opened = dict(
        contact(),
        status="open",
        pressure=0,
        total=2.5,
        shear=0,
        limit=0,
        opening=3,
        gap=3,
    )
    d = {
        "meshHash": "a" * 64,
        "wet": True,
        "birth": False,
        "sha256": "b" * 64,
        "schema": "soil-fem-stage-result/13",
        "points": points,
        "frames": [
            {"name": name, "values": [opened] + [contact() for _ in range(31)]}
            for name in joint.STAGES
        ],
    }
    frames = [
        {
            "frame_index": i,
            "name": name,
            "active_joint_m2": 1,
            "opening_percent": 100 / 64,
            "sliding_percent": 6300 / 64,
            "effective_contact_kpa": 90 * 63 / 64,
        }
        for i, name in enumerate(joint.STAGES)
    ]
    return d, frames


class JointPoints(unittest.TestCase):
    def read(self, data, frames):
        def wrap(name, obj):
            return (
                '<script id="'
                + name
                + '" type="application/json">'
                + json.dumps(obj, ensure_ascii=False).replace("<", r"\u003c")
                + "</script>"
            )

        report = {
            "frames": frames,
            "result": "b" * 64,
            "pages": [{"label": "接触面", "html": wrap("source", data)}],
        }
        with tempfile.TemporaryDirectory() as name:
            d = Path(name) / "WetCycle"
            d.mkdir()
            (d / "report.html").write_text(wrap("report", report), encoding="utf8")
            return joint.case(Path(name), "WetCycle")

    def test_weighted_transition(self):
        data, frames = fixture()
        case = self.read(data, frames)
        self.assertEqual(case["frames"][2]["values"][0]["status"], "open")
        self.assertEqual(case["frames"][2]["values"][0]["slip"], 0.2)
        self.assertEqual(case["frames"][2]["values"][0]["water"], 2.5)
        for key, value in (
            ("opening_percent", 100 / 32),
            ("sliding_percent", 3100 / 32),
            ("effective_contact_kpa", 90 * 31 / 32),
        ):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "disagree"):
                altered = frames.copy()
                altered[0] = {**frames[0], key: value}
                self.read(data, altered)

    def test_quadrature_topology(self):
        points = [point(n) for n in range(32)]
        joint.geometry(points, 32)
        for change in (
            {"xyz": points[1]["xyz"]},
            {"weight": -1},
            {"owners": [7, 3]},
            {"face": True},
            {"xyz": [0.98, 0.2, 0.5]},
            {"xyz": [0.1, 0.3, 0.25]},
            {"weight": 0.1},
            {"weight": math.nan},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                joint.geometry([{**points[0], **change}, *points[1:]], 32)
        with self.assertRaises(ValueError):
            joint.geometry(points, 864)

    def test_inconsistent_observation(self):
        for change in (
            {"source": "tied"},
            {"status": "open"},
            {"status": "absent"},
            {"gap": -0.09 / 1000},
            {"water": 0},
            {"total": 0},
            {"slip": -1},
            {"pressure": True},
            {"shear": 28},
            {"shear": 25},
            {"limit": 29},
            {"pressure": math.inf},
            {"water": math.nan},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                joint.field({**contact(), **change}, 0)
        with self.assertRaises(ValueError):
            joint.field(contact(), 0.21)

    def test_frame_alignment(self):
        data, frames = fixture()
        with self.assertRaises(ValueError):
            self.read(data, frames[:-1])
        with self.assertRaises(ValueError):
            self.read(data, frames[::-1])
        for field, value in (
            ("wet", False),
            ("birth", True),
            ("sha256", "c" * 64),
            ("meshHash", "a"),
        ):
            with (
                self.subTest(field=field),
                self.assertRaisesRegex(ValueError, "source"),
            ):
                self.read({**data, field: value}, frames)
        data["frames"][2]["values"].pop()
        with self.assertRaises(ValueError):
            self.read(data, frames)

    def test_only_compatible_points_can_be_compared(self):
        a = {"mesh": "abc", "points": [point(0), point(1)]}
        b = {"mesh": "abc", "points": [point(1), point(0)]}
        c = {"mesh": "abc", "points": [point(2)]}
        for cases in ([a, b, c], [a, a, {**c, "mesh": "xyz"}]):
            with (
                patch.object(joint, "case", side_effect=cases),
                self.assertRaisesRegex(ValueError, "incompatible"),
            ):
                joint.catalog(None)
        with patch.object(joint, "case", side_effect=[a, a, c]):
            self.assertEqual(joint.catalog(None), [a, a, c])

    def test_report_boundaries(self):
        raw = '<script id="report" type="application/json">{"key":1}</script>'
        self.assertEqual(joint.source(raw, "report"), {"key": 1})
        for text in ("", raw * 2):
            with self.assertRaises(ValueError):
                joint.source(text, "report")

    def test_solver_units_and_cumulative_slip(self):
        p = point(0)
        data = {
            "mesh": "m",
            "points": [p],
            "frames": [{"name": "shear", "values": [contact()]}],
        }
        pt = {
            "joint_id": "Seam",
            "position_m": p["xyz"],
            "weight_m2": p["weight"],
            "face_index": 0,
            "owner_a": 3,
            "owner_b": 7,
        }
        row = {
            "index": 0,
            "active": True,
            "opening_m": 0,
            "gap_m": -0.00009,
            "shear_traction_kpa": [0, 27, 0],
            "hydraulic": {
                "effective_contact_pressure_kpa": 90,
                "physical_pore_pressure_kpa": 2.5,
                "total_normal_pressure_kpa": 92.5,
                "friction_limit_kpa": 27,
            },
            "interval": {"slip_m": 0.00001},
        }
        state = {"accumulated_plastic_slip_m": 0.0002, "status": "slip"}
        solver = {
            "joint_integration_points": [pt],
            "provenance": {"mesh_sha256": "m"},
            "frames": [
                {
                    "name": "shear",
                    "joint_results": {"points": [row]},
                    "state": {"joints": {"points": [state]}},
                }
            ],
        }
        joint.verify_result(data, solver)
        for obj, key, value in (
            (pt, "face_index", 1),
            (state, "status", "open"),
            (state, "accumulated_plastic_slip_m", 0.2),
            (row, "index", 2),
            (row, "active", False),
            (row, "gap_m", 0),
        ):
            with (
                self.subTest(key=key),
                patch.dict(obj, {key: value}),
                self.assertRaises(ValueError),
            ):
                joint.verify_result(data, solver)
