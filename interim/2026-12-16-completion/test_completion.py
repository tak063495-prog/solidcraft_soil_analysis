import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from correct import digest

# isort: split
from contact import grid_rule, material, partitions
from slope import plane
from surface import integrate

HERE = Path(__file__).resolve().parent


class Benchmark(unittest.TestCase):
    def test_mesh(self):
        old, _, unit = plane.setup(4, 1350)
        for stagger in (False, True):
            p, c, d = plane.retriangulate(4, stagger=stagger)
            self.assertEqual(len(c), 6400)
            self.assertEqual(d, 4 * unit)
            self.assertEqual(np.any(p != 4 * old), stagger)
            det = np.linalg.det(p[c[:, 1:]] - p[c[:, :1]])
            self.assertGreater(det.min(), 0)
            self.assertAlmostEqual(det.sum() / d**2, 440)
        with self.assertRaises(ValueError):
            plane.retriangulate(2, stagger=True)

    def test_slope_replay(self):
        data = json.loads((HERE / "slope.json").read_text())["cases"]
        for name in ("staggered", "delaunay"):
            row = data[name]
            self.assertEqual(row["elements"], 6400)
            self.assertAlmostEqual(row["force_kn"], 4400)
            self.assertEqual(row["history"][-1][:2], [1.0, 1.35])
            self.assertEqual(len(row["history"]), row["rust"]["increments"])
            self.assertLess(row["rust"]["relative_free_residual"], 1e-9)
            a, b = map(np.array, (row["observations_mm"], row["reference_mm"]))
            self.assertEqual(a.shape, (661, 2))
            self.assertAlmostEqual(
                np.linalg.norm(a - b) / np.linalg.norm(b), row["relative_l2"]
            )
        self.assertLess(
            data["staggered"]["relative_l2"], data["delaunay"]["relative_l2"]
        )


class Surface(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / ("test.exe" if os.name == "nt" else "test")
        subprocess.run(
            ["rustc", "--edition=2024", "-O", HERE / "surface.rs", "-o", cls.exe],
            check=True,
        )
        cls.ix = np.stack([np.arange(15), np.arange(10, 25)])

    def test_uniform_history(self):
        # Multiple substeps, slip, unloading, complete opening and recontact.
        jumps = (
            np.array(
                [
                    [0, 0, -6],
                    [1, 1, -6],
                    [17, 5, -4],
                    [15, 4, -4],
                    [0, 0, 5],
                    [2, 7, -2],
                ],
                float,
            )
            * 1e-5
        )
        history = np.repeat(jumps[:, None, :], 25, axis=1)
        shape, w = grid_rule(0, self.ix)
        expected = []
        tau = np.zeros((len(w), 2))
        old = shape @ history[0]
        for row in history[1:]:
            new = shape @ row
            tau = material(old, new, tau, partitions(old, new))[0][:, :2]
            expected.append((shape.T * w) @ tau)
            old = new
        for rotation in (0, 1, 2):
            f, e, m = integrate(
                self.exe, history, self.ix, False, 1e-11, rotation=rotation, start=1
            )
            np.testing.assert_allclose(f, expected, rtol=0, atol=2e-13)
            np.testing.assert_array_equal(f[-2], 0)
            self.assertFalse(m[:, :, 3].any())
            self.assertLess(abs(e).max(), 2e-13)

    def test_partial_face(self):
        # Two unit-reference triangles with gap = 1e-4 * (lambda_0 - 1/2).
        # The exact integral of the sliding traction is 60 * 5 / 48 kN.
        ix = np.tile(np.arange(15), (2, 1))
        lam = np.array([i / 4 for i in range(5) for _ in range(5 - i)])
        hist = np.zeros((3, 25, 3))
        hist[0, :, 2] = -1e-4
        hist[1:, :15, 2] = (lam - 0.5) * 1e-4
        hist[1:, :15, 0] = 2e-4
        f, e, m = integrate(
            self.exe,
            hist,
            ix,
            False,
            1e-11,
            workers=1,
            start=0,
            depth=7,
            guard=5,
            memory=4,
            rotation=2,
            interpolation=1e-18,
        )
        np.testing.assert_allclose(f[:, :, 0].sum(axis=1), 6.25, rtol=0, atol=1e-12)
        np.testing.assert_array_equal(f[:, :, 1], 0)
        self.assertGreater(m[:, :, 2].min(), 1)
        self.assertFalse(m[:, :, 3].any())
        self.assertLess(abs(e).max(), 1e-12)

    def test_quartic_stick(self):
        hist = np.random.default_rng(18).normal(0, 1e-6, (3, 25, 3))
        hist[:, :, 2] = -2e-4
        shape, w = grid_rule(1, self.ix)
        f, _, _ = integrate(self.exe, hist, self.ix, True, 1e-11, start=1)
        expected = (shape.T * w) @ shape @ hist[1:, :, :2] * 2e5
        np.testing.assert_allclose(f, expected, atol=2e-15, rtol=0)
        self.assertNotEqual(digest(hist[1:]), digest(hist))


class Bounds(unittest.TestCase):
    def test_positive_weights(self):
        for side in ("plus", "minus"):
            x = json.loads((HERE / (side + "-operator.json")).read_text())["operators"]
            for key in ("coupled", "radial"):
                row = x[key]
                w = np.array(row["weights"], object)
                a = np.array(row["numerator"], object)
                self.assertTrue(np.all(w > 0) and np.all(a >= 0))
                v = (a @ w) * row["scale"]
                self.assertTrue(np.all(v <= row["upper"] * w * row["denominator"]))
                self.assertTrue(np.all(v >= row["lower"] * w * row["denominator"]))
                self.assertLess(row["upper"], row["scale"])
            self.assertLess(x["radial"]["upper"], x["coupled"]["lower"])


class Gate(unittest.TestCase):
    def test_saved_histories(self):
        from publish import contact

        for side in ("plus", "minus"):
            rows = contact(HERE, side)
            self.assertEqual(len(rows), 3299)
            self.assertEqual(sum(row[3] == 0 for row in rows), 1045)
            self.assertLess(max(row[1] for row in rows), 5e-11)

    def test_trigger_on_bad_interval(self):
        from surface_audit import assemble

        # The first 857 increments belong to a specific calibrated path.
        with self.assertRaisesRegex(ValueError, "different d8 path"):
            assemble(HERE, "plus", {"fields": np.zeros((1, 1))}, [])

    def test_viewer_gate(self):
        from publish import contact

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            description = {
                "direction": "plus",
                "checked": 3299,
                "normal": {"below": 3299},
                "exhausted": 0,
                "extrema": {"relative": {"max": 2e-11}},
            }
            (root / "surface-plus.json").write_text(
                json.dumps(description), encoding="utf8"
            )
            path = root / "surface-plus.csv"
            rows = [
                "step,open,relative,upper_normal_plus_rule_difference,rule_difference,with_normal,yield,depth,leaves"
            ]
            for j in range(858, 4157):
                opened = 1050 <= j <= 2002 or 3614 <= j <= 3705
                counts = "0,0" if opened else "10,200"
                rows.append(f"{j},{int(opened)},2e-11,4e-11,1e-11,3e-11,0,{counts}")
            path.write_text("\n".join(rows), encoding="utf8")
            self.assertEqual(len(contact(root, "plus")), 3299)
            for bad in (
                rows[:-1],
                rows[:1] + [rows[2]] + rows[2:],
                rows[:-1] + [rows[-1].replace("4e-11", "1e-10")],
            ):
                path.write_text("\n".join(bad), encoding="utf8")
                with self.assertRaises(ValueError):
                    contact(root, "plus")
