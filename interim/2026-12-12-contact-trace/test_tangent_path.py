import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from pressure_audit import blocks
from pressure_balance import LABELS, shear_rule
from tangent_path import SOLVER, binary, fields, tangential
from tangent_report import change, segment
from traction_replay import integrate


class FixedReplayTests(unittest.TestCase):
    def test_two_faces_and_scale(self):
        f = np.zeros((2, 25, 2))
        f[:, 2, 1] = 1.0
        bulk = np.zeros((2, 2, 25, 3))
        bulk[:, :, :, 2] = 1e6
        bulk[0, 0, 2, 1] = -1
        bulk[0, 1, 2, 1] = 1
        r = tangential(f, bulk, np.array([1.0, 2.0]))
        np.testing.assert_allclose(r, [0, np.sqrt(0.5)])
        self.assertEqual(segment(r, np.arange(2))["peak"]["step"], 2)
        self.assertEqual(segment(np.array([1e-10]), np.arange(1))["over"], 1)
        with self.assertRaises(ValueError):
            tangential(f, bulk, np.zeros(2))

    def test_cancellation_is_not_a_field_comparison(self):
        a = (np.zeros((1, 25, 2)), np.zeros((1, 2)), np.array([9.0]))
        b = (*a[:2], np.array([4.0]))
        row = change(a, b, np.ones(1))
        self.assertIsNone(row["signed_integral"]["relative"])
        self.assertEqual(row["instantaneous_slip_norms"]["relative"], 0.5)

    def test_rule_binding(self):
        ids = np.stack((np.arange(15), np.arange(10, 25)))
        self.assertEqual(shear_rule(ids, 1, 2, None), (1, 2, None))
        for depth in (2, 4.0, 7, False):
            with self.assertRaises(ValueError):
                shear_rule(ids, None, None, depth)
        q, w, rule = shear_rule(ids, None, None, 3)
        self.assertEqual(rule["points"], 4608)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            data = np.column_stack([w, q])
            self.assertEqual(binary(p / "grid", data, False), rule["sha256"])
            self.assertEqual(binary(p / "grid", data, True), rule["sha256"])
            meta = {
                "side": "plus",
                "source": {},
                "state": "complete",
                "accepted": 4156,
                "columns": LABELS,
                "shear_quadrature": rule,
                "blocks": [],
            }
            (p / "record.json").write_text(json.dumps(meta))
            for wrong in (None, {**rule, "sha256": "changed"}):
                with self.assertRaisesRegex(ValueError, "pressure-balanced"):
                    list(blocks(p, "plus", {"files": {}}, rule=wrong))
            with self.assertRaisesRegex(ValueError, "incomplete accepted"):
                list(blocks(p, "plus", {"files": {}}, rule=rule))

    def test_response_shape_and_counts(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "out"
            raw = np.zeros(57, dtype="<f8")
            for tail in (
                [0, 0, 1, 0],
                [0, 0, 2, 2],
                [0, 0.5, 0.5, 1],
                [1, 0, 0, np.nan],
            ):
                raw[-4:] = tail
                raw.tofile(p)
                with self.assertRaises(ValueError):
                    fields(p, 1, 1)
            with self.assertRaisesRegex(ValueError, "incomplete"):
                fields(p, 1, 2)

    @unittest.skipUnless(shutil.which("rustc"), "needs rustc")
    def test_history_against_vector_law_and_graceful_stop(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            exe = p / "test.exe"
            subprocess.run(["rustc", "--edition=2024", SOLVER, "-o", exe], check=True)
            shape = np.zeros((129, 25))
            shape[:, 0] = np.linspace(0, 1, len(shape))
            shape[:, 2] = 1 - shape[:, 0]
            weights = np.full(len(shape), 1 / len(shape))
            u = np.zeros((6, 25, 3))
            u[:, 0] = (
                np.array(
                    [
                        [0, 0, -1],
                        [2, 1, -1],
                        [4, 0, 1],
                        [6, 0, -1],
                        [-12, 10, -2],
                        [1, -7, -1],
                    ]
                )
                * 1e-5
            )
            u[:, 2] = u[:, 0] * [-0.1, 0.3, 0.6]
            binary(p / "u", u, False)
            binary(p / "q", np.column_stack([weights, shape]), False)
            stop = p / "stop"
            command = [exe, p / "u", p / "q", p / "out", stop]
            stop.touch()
            self.assertEqual(subprocess.run(command, check=False).returncode, 2)
            self.assertFalse((p / "out").exists())
            stop.unlink()
            subprocess.run(command, check=True)
            f, signed, sq, states = fields(p / "out", len(weights), len(u))
            response, _ = integrate(
                u, shape, {"q": weights}, np.ones(len(u), dtype=bool)
            )
            actual, target, counts = response["q"]
            np.testing.assert_allclose(f, actual[:, :, :2], atol=1e-13, rtol=0)
            np.testing.assert_allclose(signed, target, atol=1e-18, rtol=0)
            np.testing.assert_array_equal(states, counts)
            self.assertTrue(np.all(sq >= np.sum(signed**2, axis=1) - 1e-22))
