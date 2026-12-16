"""Checks independent of the large local solver jobs."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import overlay
import plane
import plane_report
import seam
from layers import HERE, PRIOR, build, model


def read(path):
    return json.loads(path.read_bytes())


class Cells(unittest.TestCase):
    def test_clipped_tetrahedra_reproduce_a_quadratic(self):
        a = model("z3-7-12", 1)[0]
        b = build("inward", 1, 0.125)[0]
        ia, ib, coords, den, _, region, w = overlay.overlay(a, b)
        self.assertGreater(len(ia), 192)
        self.assertAlmostEqual(sum(w[region == 1]), 0.5)

        def restrict(mesh, i, r):
            x, y, z = np.rint(np.array(mesh["nodes"]).T * 384).astype(np.int64)
            u = (x * x - 3 * y * z + 5 * x * z - y + z * z).astype(object)
            return overlay.values(u[:, None], mesh, i, r, den)

        np.testing.assert_array_equal(
            restrict(a, ia, coords[:, :, :4]), restrict(b, ib, coords[:, :, 4:])
        )

    def test_volume_comparison(self):
        result = read(HERE / "overlay.json")
        self.assertEqual(result["overlay_elements"], 43000)
        self.assertEqual(result["barycentric_denominator"], 2520)
        self.assertEqual(
            result["artifacts"],
            [
                read(HERE / "pressure.json")["z3-7-12"]["runs"][1]["artifact"],
                read(PRIOR / "nc-results.json")["reference"]["artifact"],
            ],
        )
        for row in result["stages"]:
            self.assertTrue(0 < row["max_nm"] - row["min_nm"] <= 2)
        last = result["stages"][-1]
        self.assertEqual(last["max_nm"], 33310)
        self.assertAlmostEqual(last["relative_l2"], 0.004057577177728354)

    def test_interior_edge_and_singular_extrema(self):
        pts = ((0, 0), (1, 0), (0, 1), (Q(1, 2), 0), (Q(1, 2), Q(1, 2)), (0, Q(1, 2)))
        for f, expected in (
            (lambda x, y: -2 + (x - Q(1, 3)) ** 2 + (y - Q(1, 5)) ** 2, 2),
            (lambda x, y: 3 - (x - Q(1, 3)) ** 2 - (1 - x - y), 3),
            (lambda x, y: 1 - (x - Q(1, 4)) ** 2, 1),
            (lambda x, y: 1 + x + y, 2),
        ):
            self.assertEqual(
                max(v[0] for v in seam.candidates([Q(f(x, y)) for x, y in pts])),
                expected,
            )
        self.assertEqual(seam.tessellation().shape, (288, 6, 2))

    def test_shipped_mesh_and_bad_layers(self):
        e = HERE.parents[1] / "examples"
        for name, expected in zip(
            ("nc-cell-t192-mesh", "ground-nc-cell", "stages-nc-cell-inward"),
            model("z3-7-12", 1),
            strict=True,
        ):
            self.assertEqual(read(e / (name + ".json")), expected)
        for bad in (
            ((0.0, 0.3, 0.5), (0.5, 0.6, 0.8, 1.0)),
            ((0.0, 0.3, 0.5), (0.5, 0.5, 1.0)),
            ((0.0, 0.3, 0.4), (0.5, 0.7, 1.0)),
        ):
            with self.assertRaises(ValueError):
                build("inward", 1, 0.3, layer_grid=bad)

    def test_all_stages_and_common_reference(self):
        cases = read(HERE / "pressure.json")
        peaks = read(HERE / "seam.json")
        previous = read(PRIOR / "nc-results.json")["layouts"]["inward-2"]
        self.assertEqual(len(cases), 9)
        self.assertEqual(sum(len(x["runs"]) for x in cases.values()), 12)
        for name, r in cases.items():
            for row, face in zip(r["runs"], peaks[name]["cases"], strict=True):
                self.assertEqual(row["artifact"], face["artifact"])
                self.assertEqual(len(row["stages"]), 4)
                for s in row["stages"]:
                    self.assertEqual(s["accepted_progress"], 1)
                    self.assertLessEqual(s["accepted_force_residual"], 1e-10)
                for v in face["peaks_vs_2592"]:
                    self.assertIn(v["upper_nm"] - v["lower_nm"], (0, 1))
                    self.assertTrue(all(0 <= q <= 1 for q in v["xy_m"]))
        new = peaks["z3-7-12"]
        old = peaks["inward-2"]
        for a, b in zip(new["paired_peaks"], old["paired_peaks"], strict=True):
            self.assertLess(a["upper_nm"], b["lower_nm"])
        self.assertEqual(new["paired_peaks"][-1]["upper_nm"], 10121)
        self.assertLess(
            cases["z3-7-12"]["volume"][-1]["relative_l2"],
            previous["volume"][-1]["relative_l2"],
        )


class Slope(unittest.TestCase):
    def test_partial_runs_are_separate(self):
        folder = HERE / "plane-data"
        paths = read(folder / "attempts.json")
        self.assertFalse(paths["quad16"]["completed"])
        self.assertEqual(paths["quad16"]["quadrature_points"], 7)
        for row in paths.values():
            self.assertEqual(row["completed"], row["reached"] == 1)
            self.assertEqual(row["rust"]["progress"], row["reached"])
            self.assertLess(row["rust"]["relative_free_residual"], 1e-9)
            if not row["completed"]:
                self.assertNotIn("relative_l2", row)
        result = read(folder / "cutbacks.json")
        cases = result["cases"]
        self.assertEqual(cases["sl4q2s16"]["sha256"], paths["sl4q2s16"]["sha256"])
        self.assertEqual(
            cases["sl2q2s16"]["sha256"],
            read(folder / "plane.json")["results"]["sl2q2s16"]["sha256"],
        )
        first, second, finest = [
            cases[k]["loads"] for k in ("matched1-16", "sl2q2s16", "sl4q2s16")
        ]
        self.assertEqual(first, finest[: len(first)])
        common = sorted(set(first) & set(second) & set(finest))
        self.assertEqual(result["same_load_only"], common)
        self.assertEqual(common[-1], 0.9609375)
        for gap in result["relative_l2"]:
            self.assertEqual(len(gap), len(common))
            self.assertTrue(np.isfinite(gap).all())

    def test_rejected_load_keeps_last_accepted_state(self):
        from unittest.mock import patch

        m = plane.Plane(1, 2)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            raw = Path(tmp) / "first.npz"
            split = Path(tmp) / "bisected.npz"
            schedule = [1 / 16, 2 / 16]
            evaluate = m.evaluate

            def reject_once(v, prior, load, f, tangent):
                nonlocal reject
                if load == 2 / 16 and reject:
                    reject = False
                    raise plane.NoReturn("test cutback")
                return evaluate(v, prior, load, f, tangent)

            # Force a cutback only on the second step's first attempt.
            for subdivide, file in [(False, raw), (True, split)]:
                reject = True
                with patch.object(m, "evaluate", side_effect=reject_once):
                    end = m.solve(1.35, 16, file, targets=schedule, subdivide=subdivide)
                self.assertEqual(end, (2 if subdivide else 1) / 16)
            with np.load(raw) as a, np.load(split) as b:
                np.testing.assert_array_equal(a["progress"][:, 0], [1 / 16])
                np.testing.assert_array_equal(
                    b["progress"][:, 0], [1 / 16, 3 / 32, 2 / 16]
                )
                np.testing.assert_array_equal(a["u"][0], b["u"][0])
                first = evaluate(
                    a["u"][0], np.zeros_like(a["stress"]), 1 / 16, 1.35, False
                )
                np.testing.assert_array_equal(first[2], a["stress"])
            self.assertEqual(schedule, [1 / 16, 2 / 16])

    def test_spectral_tangent(self):
        rng = np.random.default_rng(1350)
        trial = rng.uniform(0, 200, (500, 4))
        trial[:, 2] -= 100
        stress, jac, count = plane.return_map(trial, 1.35)
        self.assertTrue(0 < count < len(trial))
        np.testing.assert_allclose(
            stress[:, [0, 1, 3]].sum(axis=1),
            trial[:, [0, 1, 3]].sum(axis=1),
            rtol=1e-13,
        )
        for d, ce in enumerate(plane.CE.T):
            step = 1e-10
            a, b = [
                plane.return_map(trial + h * ce, 1.35, tangent=False)[0][:, :3]
                for h in (step, -step)
            ]
            np.testing.assert_allclose(
                (a - b) / (2 * step), jac[:, :, d], rtol=1e-6, atol=0.002
            )
        with self.assertRaises(plane.NoReturn):
            plane.return_map(np.array([[-500.0, -500.0, 0.0, -500.0]]), 1.35)

    def test_archived_gravity(self):
        folder = HERE / "plane-data"
        report = read(folder / "plane.json")
        self.assertEqual(report["reference_sha256"], plane_report.REFERENCE)
        self.assertEqual(len(report["results"]), 5)
        self.assertEqual(report["quadrature_refinement"]["increments"], 19)
        self.assertAlmostEqual(
            report["quadrature_refinement"]["relative_l2"], 0.0075443800267
        )
        for row in report["results"].values():
            path = folder / row["file"]
            self.assertEqual(plane_report.sha(path), row["sha256"])
            m = plane.Plane(
                row["subdivisions"], 2 if row["quadrature_points"] == 3 else 5
            )
            with np.load(path, allow_pickle=False) as a:
                u = a["u"]
                self.assertEqual(len(a["stress"]), len(m.w))
                p = a["progress"]
                self.assertEqual(p[-1, 0], 1.0)
                self.assertTrue(np.all(np.diff(p[:, 0], prepend=0.0) > 0))
                self.assertLess(p[:, 1].max(), 1e-9)
                self.assertLess(row["rust"]["relative_free_residual"], 1e-9)
                self.assertEqual(row["rust"]["increments"], len(u))
                self.assertEqual(len(m.ids), 661)
                gap = m.full(u[-1])[m.ids] - m.target
                self.assertAlmostEqual(
                    np.linalg.norm(gap) / np.linalg.norm(m.target),
                    row["relative_l2"],
                    places=12,
                )
        common = read(folder / "matched.json")
        self.assertEqual(len(common["loads"]), 49)
        self.assertLess(common["loads"][-1], 1.0)
        for item in common["rust"].values():
            self.assertEqual(item["progress"], common["loads"][-1])
            self.assertEqual(item["increments"], 49)
            self.assertLess(item["relative_free_residual"], 1e-9)
