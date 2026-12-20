"""Check split transport, signed cancellation, and the dense material predictor."""

import copy
import sys
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from fine import cy, force
from verify_tail import SCALE, B, box_gain, c, db

# isort: split
from feedback_857 import merge, records, verified
from tail import coefficients_over_time, transverse

from scripts import trial_corrections as tc


class Transport(unittest.TestCase):
    def test_separate_derivatives(self):
        # Equal and opposite contributions to the current force leave a
        # nonzero future response if one of the two patches turns.
        zero = np.zeros((25, 25), object)
        mat = np.zeros((50, 50), object)
        D = mat.copy()
        D[0, 0] = SCALE // 4
        prior = np.zeros(25, object)
        prior[0] = 12
        result = box_gain(
            (mat, zero, D, zero), prior, np.zeros(25, object), Fraction(0)
        )
        self.assertEqual(result.tolist(), [3 * B] + [0] * 24)
        mat[0, 0] = SCALE // 2
        both = box_gain((mat, zero, D, zero), prior, np.zeros(25, object), Fraction(0))
        self.assertEqual(both[0], 6 * B)

    def test_nonsymmetric_block(self):
        # The exported center stores a local block with input rows.
        # The physical operator maps input 0 to output 1. A second
        # nonzero block amplifies *only* the first input component.
        zero = np.zeros((25, 25), object)
        D = np.zeros((50, 50), object)
        C = D.copy()
        D[0, 1] = SCALE // 4
        C[0, 0] = SCALE // 2
        prior = np.zeros(25, object)
        prior[0] = 12
        got = box_gain((C, zero, D, zero), prior, np.zeros(25, object), Fraction(0))
        self.assertEqual(got[0], 6 * B)

    def test_transverse_remainder(self):
        rng = np.random.default_rng(913)
        m = rng.integers(-100, 100, (15, 3, 25, 2)).astype(object)
        pad = np.ones_like(m)
        s = np.full((15, 25), 210, object)
        lo, hi = 0.48, 0.52
        angles = np.linspace(lo, hi, 9)
        vectors = np.array([(np.cos(a), np.sin(a)) for a in angles])
        vertices = [
            (x, y)
            for x in (int(min(vectors[:, 0]) * B), int(max(vectors[:, 0]) * B) + 1)
            for y in (int(min(vectors[:, 1]) * B), int(max(vectors[:, 1]) * B) + 1)
        ]
        center, error = transverse(m, pad, vertices, s)
        approximate = center.reshape(15, 25, 2, 2).swapaxes(-2, -1).astype(float) / B**2
        actual = (m[:, :2] + pad[:, :2]).astype(float)
        for a, b in zip(vectors, vectors[::-1], strict=True):
            row = a[0] * actual[:, 1] - a[1] * actual[:, 0]
            target = np.stack((-b[1] * row, b[0] * row), axis=-1)
            self.assertTrue(
                np.all(
                    np.linalg.norm(approximate - target, axis=(2, 3))
                    <= error.astype(float) / B
                )
            )

    def test_progressive_sliding(self):
        q = np.array(
            [
                [[1000 + 30 * i] * 15, [500 + 15 * i] * 15, [500 - i] * 15]
                for i in range(6)
            ],
            object,
        )
        sine, loss, low = coefficients_over_time(q, np.zeros(15, object))
        self.assertEqual(list(sine), [0] * 4)
        for i in range(1, 4):
            self.assertTrue(0 < low[i] <= loss[i])
        q[-1, 2] = q[-2, 2]
        with self.assertRaises(ValueError):
            coefficients_over_time(q, np.zeros(15, object))

    def test_archive(self):
        self.assertEqual(tc.audit(db.FIXED_877_HASH, end=877), 24000)
        sector, _, _, path, _ = records(878)
        pre = c.load(sector)
        proof = c.load(path)
        verified(pre, 878)
        for side in ("plus", "minus"):
            for key in ("center", "scaled", "transferred"):
                tampered = copy.deepcopy(proof)
                tampered[side]["terms"][-1][key][0] += 1
                with self.assertRaises(ValueError):
                    merge(pre, tampered, 878)
            copy0 = copy.deepcopy(proof)
            entry = copy0[side]["checks"][0]
            entry["incoming"][0] = entry["baseline"][0] + 1
            with self.assertRaises(ValueError):
                merge(pre, copy0, 878)

    def test_mixed_force(self):
        g, _, _, _, h, w, _, M, *_ = cy.problem("minus", 3)
        ix = cy.faces(g, "minus")
        generator = np.random.default_rng(810)
        y = generator.normal(0, 2e-5, 75)
        start = generator.normal(0, 1e-5, (len(w), 3))
        end = h @ y.reshape(25, 3)
        elastic = np.zeros((len(w), 2))
        for width in (1e-5, 5e-5, 1.0):
            got = force(h, w, y, start, elastic, width, ix, M).reshape(25, 3)
            parts = cy.count_steps(start, end, width)
            q, _, _ = cy.material(start, end, elastic, parts)
            expected = h.T @ (w[:, None] * (end[:, :2] - q[:, :2] / cy.KT))
            np.testing.assert_allclose(got[:, :2], expected, atol=1e-18, rtol=1e-12)
            np.testing.assert_allclose(
                got[:, 2], M @ y[2::3] - cy.normal(y[2::3], ix), rtol=1e-12, atol=1e-18
            )


if __name__ == "__main__":
    unittest.main()
