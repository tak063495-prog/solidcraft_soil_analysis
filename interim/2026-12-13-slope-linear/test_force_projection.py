import unittest

import numpy as np
from force_audit import POINTS, analyze, check_point, extrema, grid


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        self.b = np.array([1.0, 2.0])
        self.x = self.b + [5e-10, 0]
        self.v = np.array([0.0, 1.0])
        self.rows = []
        loads = []
        for i, (name, w, t) in enumerate(grid()):
            step = self.x * [w, t]
            y = self.b - step
            shortage = int(t > 0.1)
            if not shortage:
                loads.append(y)
            self.rows.append(
                {
                    "id": i,
                    "name": name,
                    "other": w,
                    "along": t,
                    "scale_kn": 2.0,
                    "force": None if shortage else np.linalg.norm(y) / 2,
                    "norm_m": np.linalg.norm(step),
                    "shortage": shortage,
                    "required_max": 2,
                    "linear_error": np.linalg.norm(self.x - self.b)
                    / np.linalg.norm(self.b),
                }
            )
        self.loads = np.array(loads)

    def compare(self):
        return analyze(
            self.rows,
            self.loads,
            np.eye(2),
            self.b,
            self.x,
            self.v,
            self.v,
            np.sqrt(5) / 2,
        )

    def test_grid_and_reference(self):
        rows = self.compare()
        self.assertEqual(len(rows), 85)
        self.assertEqual(len({(w, t) for _, w, t in grid()}), 85)
        self.assertTrue(all(r.get("mismatch", 0) == 0 for r in rows))
        self.assertEqual(rows[0]["projected_kn"], 2)
        groups = extrema(rows)
        self.assertEqual(groups["full"]["measured"], 13)
        self.assertEqual(groups["other"]["best"]["other"], 1)
        self.assertEqual(groups["mixed"]["best"]["along"], 2**-9)
        self.assertIsNone(extrema([])["other"]["best"])

    def test_tampered_grid(self):
        self.rows[-1]["along"] *= -1
        with self.assertRaisesRegex(ValueError, "candidate"):
            self.compare()

    def test_uncovered_candidate(self):
        self.rows[1]["shortage"] = 0
        with self.assertRaisesRegex(ValueError, "candidate"):
            self.compare()

    def test_incomplete_grid(self):
        self.rows.pop(1)
        with self.assertRaises(ValueError):
            self.compare()

    def test_force_must_match_vector(self):
        self.loads[-1, 1] += 0.25
        with self.assertRaisesRegex(ValueError, "norm"):
            self.compare()

    def test_incomplete_force(self):
        self.loads = self.loads[:-1]
        with self.assertRaisesRegex(ValueError, "vectors"):
            self.compare()

    def test_small_linear_error_is_not_a_failed_candidate(self):
        self.x = self.b.copy()
        with self.assertRaisesRegex(ValueError, "linear"):
            self.compare()

    def test_diagnostic_displacements_and_allocations(self):
        u = np.zeros((9963, 3), dtype="<f8")
        u[32, 2] = 1e-4
        n = np.ones(POINTS, dtype="<u8")

        def pack():
            return u.tobytes() + n.tobytes()

        check_point(pack(), 1, POINTS)
        with self.assertRaisesRegex(ValueError, "partial"):
            check_point(pack()[:-1], 1, POINTS)
        u[0, 1] = 1e-4
        with self.assertRaisesRegex(ValueError, "partitions"):
            check_point(pack(), 1, POINTS)
        u[0, 1] = 0
        n[111] = 0
        with self.assertRaisesRegex(ValueError, "partitions"):
            check_point(pack(), 1, POINTS - 1)
