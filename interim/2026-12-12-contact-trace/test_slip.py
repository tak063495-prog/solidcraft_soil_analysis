import json
import math
import unittest

import numpy as np
from local_history import CASES, HERE
from passive import compare, norm_bounds, project, report
from resultant import distance, observable, operator_bounds, virtual_tests
from slip_moments import DEPTH, mass, moments
from trace_bound import chain


def stored(label, suffix):
    return json.loads((HERE / f"{label}-{suffix}.json").read_bytes())


class Mechanics(unittest.TestCase):
    def test_degree_eight_moments(self):
        # Independent tensor Gauss integration on the unit triangle.
        nodes, w = np.polynomial.legendre.leggauss(6)
        x = (1 + nodes) / 2
        basis = []
        weights = []
        for i, u in enumerate(x):
            for j, v in enumerate(x):
                coords = np.array([(1 - u) * (1 - v), u, (1 - u) * v])
                weights.append((1 - u) * w[i] * w[j] / 2)
                basis.append(
                    [
                        24
                        * np.prod(coords**a)
                        / math.prod(math.factorial(int(z)) for z in a)
                        for a in chain.face.base.prev.ALPHA
                    ]
                )
        values = np.random.default_rng(950).normal(size=(4, 15, 2))
        areas = np.array([0.5, 0.25, 0.125, 0.125])
        integral, norm2 = moments(values, areas, mass())
        probes = np.array(basis) @ values
        np.testing.assert_allclose(
            integral, np.einsum("i,j,ijk->k", areas, weights, probes), atol=2e-15
        )
        self.assertAlmostEqual(
            norm2, np.einsum("i,j,ijk->", areas, weights, probes**2), places=14
        )

    def test_virtual_load_identity_and_perturbation(self):
        rng = np.random.default_rng(480)
        B = np.zeros((6, 28))
        B[:, :6] = np.eye(6)
        B[:, 6:12] = -np.eye(6)
        A = rng.normal(size=(28, 28))
        K = A.T @ A + np.eye(28)
        tests = virtual_tests(K, B)
        forces = rng.normal(size=6)
        u = np.linalg.solve(K, 3.7 * B.T @ forces)
        for T in tests:
            np.testing.assert_array_equal(T @ B.T, np.tile(np.eye(2), (1, 3)))
            np.testing.assert_allclose(
                T @ K @ u / 3.7, forces.reshape(3, 2).sum(axis=0), atol=1e-12
            )
            upper = operator_bounds(T, K, np.ones(28, bool), 3.7)["gain"]
            self.assertGreaterEqual(upper, np.linalg.norm(T @ K / 3.7, ord=2))
        B[0, 1] = 2
        with self.assertRaises(AssertionError):
            virtual_tests(K, B)

    def test_closed_projection_including_mixed_states(self):
        rng = np.random.default_rng(299)
        n = 700
        jump = rng.normal(size=(n, 3)) * 0.002
        jump[:, 2] = -rng.uniform(0.0003, 0.006, n)
        slip = rng.normal(size=(n, 2)) * 0.0005
        old = rng.uniform(0, 0.0002, n)
        dx = rng.uniform(0, 0.0002, n)
        central, radius = project(jump, slip, old, dx, 1.5)
        self.assertTrue(np.any(radius == old))
        self.assertTrue(np.any(radius > old))
        for _ in range(20):
            a, b = rng.normal(size=jump.shape), rng.normal(size=slip.shape)
            actual = jump + dx[:, None] * a / np.linalg.norm(a, axis=1)[:, None]
            history = slip + old[:, None] * b / np.linalg.norm(b, axis=1)[:, None]
            diff = actual[:, :2] - history
            traction = (
                diff
                * np.minimum(1, -1.5 * actual[:, 2] / np.linalg.norm(diff, axis=1))[
                    :, None
                ]
            )
            self.assertTrue(
                np.all(
                    np.linalg.norm(actual[:, :2] - traction - central, axis=1)
                    <= radius + 1e-17
                )
            )
        with self.assertRaises(AssertionError):
            project(-jump, slip, old, dx, 1.5)

    def test_zero_denominator_and_triangle_bounds(self):
        z = np.zeros((2, 2))
        weights = np.full(2, 0.5)
        self.assertEqual(norm_bounds(z, np.zeros(2), weights), (0.0, 0.0))
        v = compare(z, np.zeros(2), weights, z)
        self.assertIsNone(v["relative_min"])
        self.assertIsNone(v["relative_max"])
        r = distance(np.array([3.0, 4.0]), 1.0, np.array([0.0, 4.0]))
        self.assertEqual(r["distance_min_m3"], 2.0)
        self.assertEqual(r["distance_max_m3"], 4.0)
        self.assertIsNone(distance(np.zeros(2), 1.0, np.zeros(2))["relative_max"])


class Histories(unittest.TestCase):
    def test_coverage_and_remainder(self):
        for label in CASES:
            values = stored(label, "moments")
            self.assertEqual(values["depth"], DEPTH)
            self.assertAlmostEqual(values["area_m2"], 1.0, places=10)
            self.assertEqual(
                sum(v * 4 ** (DEPTH - d) for d, v in enumerate(values["counts"])),
                6080 * 4**DEPTH,
            )
            self.assertIsNone(values["full_history_relative_upper"])
            self.assertFalse(values["passed"])
            for row in values["records"]:
                h = row["history_l2_m2"]
                self.assertAlmostEqual(
                    row["integral_radius_m3"],
                    (row["integral_interpolation_m3"] + h) * (1 + 1e-9) + 1e-15,
                    places=23,
                )
                self.assertAlmostEqual(
                    row["l2_radius_m2"],
                    (row["l2_interpolation_m2"] + h) * (1 + 1e-9) + 1e-15,
                    places=23,
                )
                self.assertGreater(row["l2_m2"], row["l2_radius_m2"])
                self.assertGreater(
                    np.linalg.norm(row["integral_m3"]), row["integral_radius_m3"]
                )

    def test_independent_integral_and_work(self):
        for label in CASES:
            saved = stored(label, "resultant")
            self.assertEqual(observable(label), saved)
            self.assertEqual(saved["first_positive_lower"], 830)
            self.assertLess(saved["optimized"]["gain"], saved["basic"]["gain"])
            rows = {r["step"]: r for r in saved["rows"]}
            self.assertGreater(rows[830]["magnitude_min_m3"], 2.22e-10)
            for sample in stored(label, "moments")["records"]:
                row = rows[sample["step"]]
                self.assertLess(
                    row["moment_difference_m3"],
                    row["optimized"]["radius_m3"] + sample["integral_radius_m3"],
                )
                self.assertLessEqual(
                    row["magnitude_min_m3"], sample["l2_m2"] + sample["l2_radius_m2"]
                )

    def test_passive_zeros_and_onset(self):
        for label in CASES:
            data = stored(label, "passive")
            self.assertEqual(report(label), data)
            self.assertFalse(data["passed"])
            self.assertIsNone(data["full_history_relative_upper"])
            self.assertEqual(data["first_nonzero_lower"], 839)
            self.assertEqual(
                next(s["step"] for s in data["support"] if s["positive_max"]), 839
            )
            first = data["coordinates"][0]
            self.assertEqual(first["norm_max_m2"], 0)
            self.assertEqual(len(first["comparisons"]), 14)
            self.assertIsNone(first["comparisons"]["Q10"]["field"]["relative_min"])
            self.assertGreater(
                first["comparisons"]["Q16"]["integral"]["relative_min"], 0.32
            )
            self.assertGreater(
                data["coordinates"][2]["comparisons"]["Q10"]["integral"][
                    "relative_min"
                ],
                0.10,
            )
