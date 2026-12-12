"""Independent point samples, interval arithmetic and area regression checks."""

import hashlib
import math
import unittest
from fractions import Fraction

import numpy as np
from reset_area import CASES, HERE, Box, bracket, canonical, inputs, load, subdivide
from reset_map import direct, mesh, render


def estimate(u, nodes, sides, count):
    """Independent numerical check only. No assumption on ray topology in bracket()."""
    theta = (2 * math.pi / count) * np.arange(count)
    rays = np.column_stack([np.cos(theta), np.sin(theta)])
    origin = np.full((count, 2), 0.51)
    lo = np.zeros((count, 1))
    hi = np.full_like(lo, 0.23)
    assert direct(origin, u, nodes, sides).all()
    assert not direct(origin + hi * rays, u, nodes, sides).any()
    for _ in range(22):
        radius = (lo + hi) / 2
        slipping = direct(origin + radius * rays, u, nodes, sides)
        lo[slipping] = radius[slipping]
        hi[~slipping] = radius[~slipping]
    return float(math.pi * np.mean(((lo + hi) / 2) ** 2))


class Enclosures(unittest.TestCase):
    def test_outward_operations(self):
        def contains(interval, exact):
            self.assertLessEqual(Fraction(float(interval.lo)), exact)
            self.assertGreaterEqual(Fraction(float(interval.hi)), exact)

        for x in (1e-8, -0.3, 0.0, 0.75):
            for y in (1e-10, -0.03, 0.6):
                a, b = Fraction(x), Fraction(y)
                contains(Box(x) + Box(y), a + b)
                contains(Box(x) - Box(y), a - b)
                contains(Box(x) * Box(y), a * b)
                contains(Box(x).sq(), a * a)
                if y > 0:
                    contains(Box(y).inv(), 1 / b)
                    root = Box(y).root()
                    self.assertLessEqual(Fraction(root.lo) ** 2, b)
                    self.assertGreaterEqual(Fraction(root.hi) ** 2, b)
        self.assertEqual(Box(-0.3, 0.2).sq().lo, 0)
        with self.assertRaisesRegex(ValueError, "denominator"):
            Box(-1.0, 0.2).inv()

    def test_midpoint_subdivision(self):
        # Nonlinear field over a triangle. Evaluate it directly at the
        # three corners and centroid of each child.
        base = np.array([[0, 0], [1, 0], [0, 1]], dtype=float)

        def f(pt):
            x, y = pt
            return 2 * x * x + 3 * x * y + 7 * y * y - 4 * x + 8 * y + 1

        corners = np.array([f(p) for p in base])
        edge_centers = (base + np.roll(base, -1, axis=0)) / 2
        control = (
            2 * np.array([f(p) for p in edge_centers])
            - (corners + np.roll(corners, -1)) / 2
        )
        cells = subdivide(Box(np.array([[*corners, *control]])))
        vertices = np.vstack((base, edge_centers))
        for i, j in enumerate(((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5))):
            triangle = vertices[list(j)]
            expected = np.array([f(p) for p in triangle])
            self.assertTrue(np.all(cells.lo[i, :3] <= expected))
            self.assertTrue(np.all(cells.hi[i, :3] >= expected))
            average = (cells.lo[i, :3].sum() + 2 * cells.lo[i, 3:].sum()) / 9
            self.assertAlmostEqual(average, f(triangle.mean(axis=0)), places=12)


class ResetArea(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.nodes, cls.sides, cls.samples = mesh()
        cls.cases = load(HERE / "reset_area.json")["cases"]
        cls.original = load(HERE / "water.json")["cases"]

    def test_native_history_and_subdivision(self):
        self.assertEqual(set(self.cases), set(CASES))
        for name, row in self.cases.items():
            self.assertEqual(row["stable_sha256"], self.original[name]["stable_sha256"])
            self.assertEqual(
                hashlib.sha256(canonical(row["u"])).hexdigest(),
                row["displacement_sha256"],
            )
            self.assertLess(row["native_errors"]["plastic_slip_m"], 1e-13)
            self.assertLess(row["native_errors"]["traction_kpa"], 1e-8)
            self.assertLess(row["native_errors"]["jump_m"], 1e-13)
            points = np.array(self.samples[name.removeprefix("combined-")])
            u = np.array(row["u"])
            slip = direct(points[:, :2], u, self.nodes, self.sides)
            self.assertEqual(np.flatnonzero(slip).tolist(), row["sliding_indices"])
            self.assertEqual(int(slip.sum()), row["native_sliding_points"])
            self.assertAlmostEqual(points[slip, 3].sum(), row["native_area_m2"])
            self.assertEqual(len(row["bounds"]), 17)
            self.assertEqual(bracket(u, self.sides, 10), row["bounds"][:11])
            low, high = 0.0, 1.0
            for level, entry in enumerate(row["bounds"]):
                self.assertEqual(entry["depth"], level)
                self.assertLessEqual(low, entry["lower_m2"])
                self.assertGreaterEqual(high, entry["upper_m2"])
                low, high = entry["lower_m2"], entry["upper_m2"]
                self.assertEqual(high - low, entry["undecided"] / (2 * 4**level))
            self.assertLess(high - low, 1.1e-5)
            self.assertTrue(0.017 < low < high < 0.018)
            self.assertFalse(low <= row["native_area_m2"] <= high)
            if name.endswith("-4"):
                self.assertEqual(row["native_area_m2"], 0)
            else:
                self.assertGreater(row["native_area_m2"], high)

    def test_invalid_kinematics(self):
        u = np.array(self.cases[CASES[0]]["u"])
        broken = u.copy()
        broken[-1, 12, 2] += 0.01
        with self.assertRaisesRegex(ValueError, "partition"):
            inputs(broken, self.sides)
        with self.assertRaisesRegex(ValueError, "closure"):
            inputs(-u, self.sides)
        u[0, 12, 0] = float("nan")
        with self.assertRaisesRegex(ValueError, "displacement history"):
            inputs(u, self.sides)

    def test_independent_polar_estimate(self):
        for row in self.cases.values():
            last = row["bounds"][-1]
            u = np.array(row["u"])
            for count in (1024, 4096):
                approx = estimate(u, self.nodes, self.sides, count)
                self.assertLessEqual(last["lower_m2"], approx)
                self.assertGreaterEqual(last["upper_m2"], approx)

    def test_map_and_decided_triangle_centers(self):
        self.assertEqual(
            render() + "\n", (HERE / "reset.svg").read_text(encoding="utf-8")
        )


if __name__ == "__main__":
    unittest.main()
