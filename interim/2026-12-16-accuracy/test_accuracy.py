"""Local checks for the higher-order plane model and the fixed contact history."""

import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np
from endpoint import c, chain_to, db
from feedback_857 import records, verified
from quad import Quad, grid, shape
from recover import candidates
from selective_integral import priority
from substep import update

HERE = Path(__file__).resolve().parent


class Kinematics(unittest.TestCase):
    def test_interpolation(self):
        nodes = ((-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0))
        np.testing.assert_array_equal([shape(*p)[:, 0] for p in nodes], np.eye(8))
        for r, s in ((0.13, -0.4), (-0.5, 0.8), (0.01, 0.39)):
            m = shape(r, s)
            np.testing.assert_allclose(m.sum(0), [1, 0, 0], atol=1e-14)
            h = 1.0e-6
            for i, (a, b) in enumerate(((h, 0), (0, h)), 1):
                num = (shape(r + a, s + b) - shape(r - a, s - b))[:, 0] / (2 * h)
                np.testing.assert_allclose(num, m[:, i], atol=1.0e-9)

    def test_affine(self):
        with self.assertRaises(ValueError):
            grid(10, 5)
        m = Quad(40, 20, 3)
        self.assertEqual(m.cells.shape, (800, 8))
        self.assertEqual(len(np.unique(m.ids)), 661)
        u = np.zeros_like(m.coords)
        u[:, 1] = m.coords[:, 1] * 0.001
        strain = (m.B @ u.ravel()[m.free]).reshape(-1, 3)
        np.testing.assert_allclose(
            strain, np.tile([0.0, -0.001, 0.0], (7200, 1)), atol=1.0e-15
        )
        self.assertAlmostEqual(m.w.sum(), 220.0)

    def test_substep_tangent(self):
        old = np.array(
            [[0.0, 0.0, 0.0, 0.0], [45.0, 35.0, 2.0, 40.0], [0.0, 0.0, 0.0, 0.0]]
        )
        e = np.array(
            [
                [0.002, -0.0001, 0.001],
                [0.001, 0.0005, 0.002],
                [0.00001, 0.00001, 0.00001],
            ]
        )
        for n in (1, 2, 4):
            stress, jac, plastic = update(old, e, 1.35, n, tangent=True)
            self.assertGreater(plastic, 0)

            def sigma(de, n=n):
                return update(old, e + de, 1.35, n, tangent=False)[0]

            np.testing.assert_allclose(stress, sigma(0))
            h = 1e-9
            for i, de in enumerate(np.eye(3) * h):
                numeric = (sigma(de) - sigma(-de))[:, :3] / (2 * h)
                np.testing.assert_allclose(jac[:, :, i], numeric, rtol=1e-6, atol=0.001)

    def test_rollback_limit(self):
        self.assertEqual(
            candidates(np.array([0.5, 0.75, 0.875, 0.9375]), 0.125), [4, 3]
        )
        self.assertEqual(candidates(np.arange(1, 8) / 8, 0.5), [7])
        with self.assertRaises(ValueError):
            candidates(np.array([0.5, 0.75, 1.0]), 0.25)


class Contact(unittest.TestCase):
    def test_history(self):
        history, head = chain_to(858)
        self.assertEqual(head, db.FIXED_858_HASH)
        for row in history[858]["sides"].values():
            self.assertTrue(row["fixed_correction"])
            self.assertNotIn("saved", row)
            self.assertLess(row["after"]["upper"], 10**8)
        pre = c.load(records(859)[0])
        self.assertEqual(pre["prior"], head)
        for item in verified(pre, 859).values():
            self.assertLess(item["history_upper"], item["sector_history_upper"])
        with self.assertRaises(ValueError):
            verified({**pre, "prior": db.REFINED_857_HASH}, 859)

    def test_next_history_not_a_residual(self):
        history, head = chain_to(859)
        self.assertEqual(head, db.FIXED_859_HASH)
        self.assertEqual(history[859]["prior"], db.FIXED_858_HASH)
        pre = c.load(records(860)[0])
        self.assertEqual(pre["prior"], head)
        for side, item in verified(pre, 860).items():
            self.assertLess(item["history_upper"], item["sector_history_upper"])
            self.assertNotIn("after", item)
            endpoint = history[859]["sides"][side]
            self.assertLess(endpoint["after"]["upper"], 10**8)
            self.assertEqual(endpoint["selection_coverage"], [4, 5])
        with self.assertRaises(ValueError):
            chain_to(max(db.FIXED_FILES) + 1)

    def test_mismatched_field(self):
        from tempfile import TemporaryDirectory

        from endpoint import FIELDS, candidate_field

        with TemporaryDirectory() as temp:
            p = Path(temp) / "swapped.npz"
            np.savez(p, u=np.zeros((2, 750)))
            with self.assertRaisesRegex(ValueError, "different displacement field"):
                candidate_field(p, 858, "minus")
        for side, h in c.load(db.FIXED_858)["input_sha256"].items():
            self.assertEqual(h, FIELDS[858, side])

    def test_fixed_not_updated(self):
        with self.assertRaisesRegex(ValueError, "fixed correction"):
            c.solve(*([None] * 8), corrections=1, fixed_ticks=[0] * 600)

    def test_coverage(self):
        rows = [(1, x, None) for x in (7, 2, 1)]
        self.assertEqual(priority(rows), [0])
        self.assertEqual(priority(rows, coverage=Fraction(4, 5)), [0, 1])
        with self.assertRaises(ValueError):
            priority(rows, coverage=Fraction(5, 4))


class ArchivedResults(unittest.TestCase):
    def test_reference_and_loads(self):
        from publish import comparison

        d = comparison()
        m = d["cases"]
        target = np.array(d["nodes"])[:, 2:]
        for key, row in m.items():
            with self.subTest(path=key):
                q = row["rust"]
                self.assertAlmostEqual(row["area_m2"], 220.0, places=8)
                self.assertLess(q["relative_free_residual"], 1.0e-9)
                self.assertLess(q["stress_error_kpa"], 1.0e-8)
                self.assertLess(q["reaction_error_kn"], 1.0e-6)
                curve = np.array(row["curve"])
                self.assertTrue(np.all(np.diff(curve[:, 0], prepend=0) > 0))
                self.assertTrue(0 < q["progress"] <= 1)
                self.assertAlmostEqual(curve[-1, 1], row["peak_mm"])
                if q["progress"] == 1:
                    self.assertEqual(row["samples"], 661)
                    field = np.array(row["field"])
                    self.assertAlmostEqual(
                        np.linalg.norm(field - target) / np.linalg.norm(target),
                        row["relative_l2"],
                        places=13,
                    )
                    np.testing.assert_allclose(
                        np.linalg.norm(field - target, axis=0)
                        / np.linalg.norm(target, axis=0),
                        row["xz_l2"],
                        rtol=1.0e-12,
                        atol=0.0,
                    )
                else:
                    self.assertNotIn("relative_l2", row)
                    self.assertNotIn("field", row)
                if "restart" in row:
                    k = row["prefix"]
                    np.testing.assert_array_equal(
                        curve[:k], m[row["restart"]]["curve"][:k]
                    )
                    self.assertEqual(curve[k - 1, 0], row["switch"])
        self.assertEqual(m["qt64"]["elements"], 6400)
        self.assertLess(m["qt64"]["relative_l2"], 0.072)
        self.assertGreater(m["qt64"]["relative_l2"], 0.05)
        self.assertLess(m["back60"]["rust"]["progress"], 1.0)
        for name in ("tail128", "tail256", "q3n2s32", "retrytail512"):
            self.assertEqual(m[name]["elements"], 800)
            self.assertLess(m[name]["relative_l2"], 0.05)
        self.assertGreater(m["tail64"]["relative_l2"], 0.1)
        self.assertGreater(m["retryqt128"]["relative_l2"], 0.3)

    def test_slip_comparisons(self):
        import json

        report = json.loads((HERE / "slip.json").read_bytes())
        last = report["last"]
        self.assertEqual(chain_to(last)[1], report["chain"])
        self.assertEqual(set(report["sides"]), {"plus", "minus"})
        for side in report["sides"].values():
            self.assertEqual(set(side), {"p8", "4", "5", "6"})
            self.assertTrue(side["p8"]["exceeds"]["field"])
            for path, item in side.items():
                self.assertEqual(
                    [r["step"] for r in item["endpoints"]], list(range(858, last + 1))
                )
                for metric in ("field", "signed"):
                    if path != "p8":
                        self.assertEqual(item["exceeds"][metric], [])
                    for r in item["endpoints"]:
                        self.assertEqual(r[metric]["status"], "below")
                        self.assertLessEqual(r[metric]["upper_ppb"], 10**6)


if __name__ == "__main__":
    unittest.main()
