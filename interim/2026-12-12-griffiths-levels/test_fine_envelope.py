"""Cross-check exact projected Bernstein controls against the Tet10 Lagrange basis."""

import unittest

import numpy as np
from fine_compare import REPORT, VIEW, compare, render, subdivide
from fine_envelope import (
    EDGES,
    OUT,
    PAIRS,
    bounds,
    corrected,
    history,
    integers,
    nets,
    read,
)


def tetra(weights, t, width, slots, nodes):
    # Direct Tet10 interpolation with denominator (sum(weights) * width)^2.
    q = sum(weights) * width
    b = [0] * 4
    for w, (a, c) in zip(weights, slots, strict=True):
        b[a] += int(w) * (width - t)
        b[c] += int(w) * t
    shape = [x * (2 * x - q) for x in b] + [4 * b[i] * b[j] for i, j in EDGES]
    return sum(x * p for x, p in zip(shape, nodes, strict=True))


def polynomial(c, weights, t, width):
    depth = [(width - t) ** 2, 2 * t * (width - t), t * t]
    return sum(
        weights[i]
        * weights[j]
        * (1 if i == j else 2)
        * sum(x * p for x, p in zip(depth, row, strict=True))
        for (i, j), row in zip(PAIRS, c, strict=True)
    )


class InterpolationTests(unittest.TestCase):
    def test_binary_vectors_and_outward_rounding(self):
        arr = np.array([2.0**-90, -(2.0**-10), 3.5])
        u, s = integers(arr)
        self.assertEqual(u.tolist(), [1, -(2**80), 7 * 2**89])
        self.assertEqual(s, 2**90)
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            integers([np.nan])
        self.assertEqual(corrected(0, s), 2)
        self.assertEqual(corrected(16, 10**12), 3)
        self.assertEqual(corrected(17, 10**12), 4)

    def test_exact_nonuniform_sampling_in_all_three_cells(self):
        rng = np.random.default_rng(8056)
        u = rng.integers(-10000, 10001, (30, 2)).astype(object) * 2**57
        cells = np.arange(30).reshape(3, 10)
        slots = np.array(
            [
                [[0, 3], [2, 2], [1, 1]],
                [[3, 3], [2, 0], [1, 1]],
                [[1, 1], [2, 2], [3, 0]],
            ]
        )
        controls = nets(u, cells, slots)
        cap = bounds(controls)[0]
        children = subdivide(controls[0])
        self.assertLessEqual(max(bounds(children)), 16**2 * cap)
        for _ in range(96):
            x, y, z = map(int, rng.integers(1, 21, size=3))
            weights = [x, y, z]
            t = int(rng.integers(0, 14))
            direct = []
            for i in range(3):
                d = tetra(weights, t, 13, slots[i], u[cells[i]])
                p = polynomial(controls[0, i], weights, t, 13)
                np.testing.assert_array_equal(p, 4 * d)
                direct.append(d)
                original = (
                    [2 * x + y + z, y, z],
                    [x, 2 * y + x + z, z],
                    [x, y, 2 * z + x + y],
                    [x + z, x + y, y + z],
                )
                for k, v in enumerate(original):
                    for j in (0, 1):
                        a = tetra(v, t + 13 * j, 26, slots[i], u[cells[i]])
                        b = polynomial(
                            children[k, i, :, 2 * j : 2 * j + 3], weights, t, 13
                        )
                        np.testing.assert_array_equal(b, 4 * a)
            for a, b in PAIRS:
                self.assertLessEqual(
                    16 * sum(q * q for q in direct[a] - direct[b]),
                    cap * (sum(weights) * 13) ** 4,
                )

    def test_same_tetrahedron_interior_peak_and_cancellation(self):
        field = np.zeros((1, 3, 6, 3, 2), dtype=object)
        field[:, :, :, 1, 0] = 91
        self.assertEqual(bounds(field)[0], 91**2)
        # A common quadratic translation varying across the triangle cancels.
        field += np.arange(6, dtype=object).reshape(1, 1, 6, 1, 1) * 2**74
        self.assertEqual(bounds(field)[0], 91**2)
        self.assertEqual(max(bounds(subdivide(field[0]))), (8 * 91) ** 2)


class StoredSlopeTests(unittest.TestCase):
    def test_nine_verified_frames(self):
        result = history()
        self.assertEqual(result, read(OUT))
        self.assertIsNone(result["benchmark_verdict"])
        self.assertFalse(result["independent_full_width_solve"])
        self.assertEqual(result["depth_limit_pm_floor"], 124415391)
        self.assertEqual(
            [r["within_depth_limit"] for r in result["frames"]], [None] * 8 + [True]
        )
        last = result["frames"][-1]
        self.assertTrue(last["nominal_attained"])
        self.assertEqual(last["node"], 102)
        self.assertEqual(last["rounded_mesh_pm_ceil"], 117300276)

    def test_two_meshes_and_exact_threshold(self):
        summary, rows = compare()
        self.assertEqual(summary, read(REPORT))
        self.assertEqual(render(summary, rows), VIEW.read_bytes())
        self.assertEqual(summary["single"]["exceeded"], [157, 158, 159])
        self.assertEqual(len(summary["single"]["refined"]), 10)
        self.assertEqual(summary["reflected"]["within"], 1600)
        self.assertGreater(summary["scores"][1][0], summary["scores"][0][0])
        self.assertGreater(summary["scores"][1][1], summary["scores"][0][1])
        for row in rows:
            for k in (6, 9):
                low, high, status = row[k : k + 3]
                self.assertLessEqual(low, high)
                self.assertEqual(status, 2 if low > 124415391 else 0)
                self.assertEqual(status == 0, high <= 124415391)
