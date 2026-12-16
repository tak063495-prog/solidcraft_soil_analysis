"""Checks on the discrete controls, rollback, and independent replay records."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from frozen import replay
from original_tri6 import HERE, model, plane
from publish_continued import MESH, report
from reproduce import schedule
from search import State, trial


class Checks(unittest.TestCase):
    def test_positive_rules(self):
        for order in (2, 4, 5, "vertex"):
            pts, w = plane.quadrature(order)
            self.assertTrue(np.all(pts >= 0) and np.min(w) > 0)
            np.testing.assert_allclose(pts.sum(1), 1.0, atol=5e-15, rtol=0)
            for i in range(3):
                for j in range(3):
                    self.assertAlmostEqual(
                        w @ (pts[:, i] * pts[:, j]),
                        1 / (6 if i == j else 12),
                        places=13,
                    )

    def test_same_connectivity(self):
        m = model("2")
        self.assertEqual(m.cells.shape, (6400, 6))
        self.assertEqual(m.coords.shape, (13041, 2))
        for rule in ("vertex", "4"):
            other = model(rule)
            for k in ("cells", "coords", "ids", "free", "load"):
                np.testing.assert_array_equal(getattr(m, k), getattr(other, k))
            self.assertAlmostEqual(other.w.sum(), 220.0)

    def test_rollback(self):
        class Fake:
            iterations = 0

            def newton(self, v, stress, t, *args):
                np.testing.assert_array_equal(stress, np.array([1.0]))
                return np.array([t]), None, 1

            def evaluate(self, v, stress, q, *args):
                return 0.0, None, stress + 1, None, 0, 0.0

        from unittest.mock import patch

        m = Fake()
        base = State(
            [[0.25], [0.5]], [np.array([0.0]), np.array([0.1])], np.array([1.0])
        )
        with patch("frozen.predict", return_value=np.array([1.0])):
            tip = replay(m, base, [0.6, 0.7, 0.8])
        self.assertEqual([r[0] for r in tip.rows], [0.25, 0.5, 0.8])
        self.assertEqual(base.load, 0.5)
        np.testing.assert_array_equal(tip.stress, [2.0])
        for bad in ([0.6, 0.6], [0.5, 0.6], [0.6, 1.01], [0.7, 0.65], [0.7]):
            with self.assertRaises(ValueError):
                replay(m, base, bad)

    def test_report(self):
        data = report()
        slope = data["slope"]
        self.assertEqual(slope["mesh"], MESH)
        self.assertEqual(len(data["contacts"]), 2 * (data["end"] - 857))
        self.assertEqual(slope["history"][-1][0], slope["trials"][-1])
        diag = json.loads((HERE / "switch.json").read_bytes())
        self.assertEqual(diag["sha256"], slope["sha256"])
        self.assertEqual(diag["start"], slope["rust"]["progress"])
        self.assertEqual(diag["trials"][0]["target"], 1.0)

    def test_dropped_trial(self):
        class Failed:
            def newton(self, *args):
                return None

        state = State([[0.5], [0.7]], [np.array([0.1]), np.array([0.25])], np.ones(4))
        self.assertIsNone(trial(Failed(), state, 0.85, 1, 25))
        np.testing.assert_equal(state.stress, np.ones(4))
        self.assertEqual(state.load, 0.7)
        with self.assertRaises(ValueError):
            trial(Failed(), state, 0.69, 1, 25)

    def test_overtaken_trial_load(self):
        from deform import climb

        s = State([[0.75]], [np.zeros(1)], np.ones(4))
        for q in (0.75, 0.7):
            self.assertIsNone(climb(None, s, s.hist, q, 0.8))

    def test_predictor(self):
        s = State(
            [[0.85], [0.93], [0.95]],
            [np.array([0]), np.array([0.05]), np.array([0.08])],
            np.ones(4),
        )
        np.testing.assert_allclose(s.predictor(0.98, 1), [0.045])
        np.testing.assert_allclose(s.predictor(0.98, 2), [0.024])

    def test_committed_loading(self):
        p = HERE / "slope.json"
        plan = schedule(p)
        self.assertGreaterEqual(plan[-1][0], 0.99916178)
        archive = json.loads(p.read_bytes())
        summary = archive["rust"]
        self.assertEqual(archive["shared_increments"], 60)
        self.assertEqual(summary["increments"], len(plan) + 60)
        self.assertEqual(summary["progress"], plan[-1][0])
        self.assertLess(summary["relative_free_residual"], 1e-9)
        self.assertLess(summary["reaction_error_kn"], 1e-6)
        self.assertLess(summary["stress_error_kpa"], 1e-8)
        self.assertEqual("relative_l2" in archive, plan[-1][0] == 1)
        with TemporaryDirectory() as folder:
            changed = Path(folder) / "wrong.json"
            for key, wrong in [
                ("diagonal", "quarter"),
                ("mode", "reduction"),
                ("elements", 800),
                ("points_per_element", 6),
            ]:
                changed.write_text(json.dumps({**archive, key: wrong}), encoding="utf8")
                with self.assertRaises(ValueError):
                    schedule(changed)


if __name__ == "__main__":
    unittest.main()
