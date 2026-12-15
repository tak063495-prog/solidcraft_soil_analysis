"""Regression checks for all previously unresolved shear steps and the P4 grid."""

import unittest

import numpy as np
from check_radial_grid import replay, shape
from normal_opening import FACES
from normal_rational import POWERS
from radial_report import OUT, PAGE, compare, load, render, status


class OnsetAudit(unittest.TestCase):
    def test_direct_midpoints_reproduce_quartics(self):
        face = (np.array(POWERS) / 4) @ FACES
        nodes, ix = np.unique(face.reshape(-1, 2), axis=0, return_inverse=True)
        ix = ix.reshape(2, 15)
        np.testing.assert_allclose(shape(nodes, ix), np.eye(25), atol=1e-14)
        points = np.random.default_rng(830).random((500, 2))
        basis = shape(points, ix)
        for i in range(5):
            for j in range(5 - i):
                actual = basis @ (nodes[:, 0] ** i * nodes[:, 1] ** j)
                np.testing.assert_allclose(
                    actual, points[:, 0] ** i * points[:, 1] ** j, atol=1e-14
                )

    def test_grid_requires_initial_stick_and_single_update(self):
        jump = np.zeros((2, 1, 6))
        jump[:, :, [2, 5]] = -0.00002
        jump[1, 0, 0] = 0.00004
        result = list(replay(np.ones((1, 1)), jump))
        self.assertAlmostEqual(result[0][0, 0, 0], 0.00001)
        with self.assertRaisesRegex(ValueError, "initial"):
            list(replay(np.ones((1, 1)), jump[::-1]))
        jump[1, 0, 0] = 0.00006
        with self.assertRaisesRegex(ValueError, "multiple"):
            list(replay(np.ones((1, 1)), jump))

    def test_all_early_intervals_preserve_the_strict_limit(self):
        report, series = compare()
        self.assertEqual(report, load(OUT))
        self.assertEqual(render(report, series), PAGE.read_bytes())
        self.assertFalse(report["continuum_equilibrium_certified"])
        self.assertIsNone(report["absolute_error_upper"])
        expected = {
            "plus": [830, 831, 832, 835, 838, 839, 852],
            "minus": [830, 831, 832, 834, 838, 840, 842, 843, 852, 864],
        }
        for side, rows in series.items():
            info = report["sides"][side]
            self.assertEqual([i for i, _, _ in rows], list(range(830, 922)))
            for j, metric in enumerate(("field", "signed"), 1):
                over = expected[side]
                if side == "minus" and metric == "signed":
                    over = [i for i in over if i not in (842, 864)]
                agg = info["groups"]["all"]
                self.assertEqual(agg[metric + "_positive"], 3327)
                self.assertEqual(agg[metric + "_bounded"], 3327 - len(over))
                self.assertLess(agg[metric + "_upper_ppb"], 10**6)
                self.assertFalse(info["formerly_pending"][metric]["unknown"])
                for row in rows:
                    prior, lower, upper = row[j]
                    self.assertLessEqual(upper, prior)
                    self.assertEqual(
                        status(lower, upper), "exceeds" if row[0] in over else "within"
                    )
        self.assertEqual(series["minus"][12][1][1:], [1011428, 1042940])
        self.assertEqual(series["minus"][12][2][1:], [912436, 963660])
        self.assertEqual(series["minus"][2][1][1:], [6788932, 7145890])
        self.assertEqual(series["plus"][2][1][1:], [3900372, 4140400])
