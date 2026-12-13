import json
import unittest

import numpy as np
from stencil import (
    BASE,
    BASE_SHA,
    HERE,
    MIXED,
    RADIUS,
    derivative,
    errors,
    fourth,
    moved,
    sha,
)


class DerivativeStencil(unittest.TestCase):
    def test_mixed_column_major_cubic(self):
        # The strain-to-stress derivative is nonsymmetric. An accidental
        # transpose or a division by 2 for engineering shear cannot pass.
        tangent = np.arange(36, dtype=float).reshape(6, 6) + np.eye(6)
        x = np.array([1.0, -0.5, 0.25, 0.375, 0.125, -0.25])
        exact = (tangent + np.diag(3 * x**2))[None]
        case = {"strain": x.tolist(), "id": "probe", "count": 4}
        grids = []
        for h in (0.25, 0.125):
            cases = list(moved([case], h))
            self.assertEqual(len({c["id"] for c in cases}), 12)
            steps = np.array([c["strain"] for c in cases])
            np.testing.assert_allclose(steps[::2] - x, h * MIXED, rtol=0, atol=2e-16)
            stress = steps @ tangent + steps**3
            grids.append(derivative(stress.reshape(1, 6, 2, 6), h, MIXED))
        self.assertEqual(case["strain"], x.tolist())
        self.assertGreater(np.max(abs(grids[1] - exact)), 0.001)
        np.testing.assert_allclose(fourth(*grids), exact, rtol=0, atol=2e-13)

    def test_invalid_basis_and_unusable_differences(self):
        stress = np.zeros((1, 6, 2, 6))
        for h, basis in [(0, MIXED), (RADIUS, MIXED * 2), (RADIUS, np.eye(3))]:
            with self.assertRaisesRegex(ValueError, "grid"):
                derivative(stress, h, basis)
        stress[0, 0, 0, 2] = np.nan
        with self.assertRaisesRegex(ValueError, "derivative"):
            derivative(stress, RADIUS, np.eye(6))
        x = np.zeros((1, 6, 6))
        with self.assertRaisesRegex(ValueError, "grids"):
            fourth(x, x[:0])
        with self.assertRaisesRegex(ValueError, "scale"):
            errors([({"point": 351, "id": "p"}, None)], x, x)

    def test_either_error_disqualifies_the_result(self):
        calls = [({"point": 351, "id": str(i)}, None) for i in range(3)]
        ref = np.ones((3, 6, 6))
        ref[1] *= 1e4
        ref[1, 0, 1] = 0
        analytic = ref.copy()
        analytic[0, 0, 0] += 1e-6
        analytic[1, 0, 1] += 1e-6
        score = errors(calls, ref, analytic)
        self.assertEqual(score["unmet_ids"], ["0", "1"])
        self.assertEqual(score["element_passes"], 2)
        self.assertEqual(score["frobenius_passes"], 2)
        self.assertEqual(score["both"], 1)

    def test_saved_comparisons(self):
        self.assertEqual(sha(BASE), BASE_SHA)
        data = json.loads((HERE / "stencil.json").read_bytes())
        prior = json.loads(BASE.read_bytes())
        self.assertEqual(data["probe_sha256"], prior["probe_sha256"])
        self.assertEqual(data["baseline_sha256"], BASE_SHA)
        self.assertEqual((data["outer"], data["inner"]), (2e-7, 1e-7))
        np.testing.assert_array_equal(data["mixed"], MIXED)
        for tag, n, distinct in [("P9", 848, 1612), ("P20", 8, 16)]:
            part = data[tag]
            self.assertEqual(part["distinct_partitions"], distinct)
            self.assertEqual(part["new_primal_calls"], distinct * 36)
            self.assertEqual(
                part["checks"]["axis-2e-07"], prior[tag]["hashes"]["2e-07"]
            )
            self.assertEqual(len(part["checks"]), 4)
            for method in ("fixed_16", "selected"):
                prev = prior[tag]["methods"][method][0]
                axis = part["results"]["axis"][method]["outer"]
                self.assertEqual(axis["unmet_ids"], prev["unmet_ids"])
                for basis in ("axis", "mixed"):
                    scores = part["results"][basis][method]
                    for name, expected in [("outer", 0), ("half", 0), ("fourth", n)]:
                        row = scores[name]
                        self.assertEqual((row["evaluated"], row["both"]), (n, expected))
                        self.assertEqual(len(row["unmet_ids"]), n - expected)
                    high = scores["fourth"]
                    self.assertLess(high["max_element"]["value"], 1e-6)
                    self.assertLess(high["max_relative_frobenius"]["value"], 2e-8)
