import json
import unittest

import numpy as np

from return_direction import HERE, measure, split


class DirectionTest(unittest.TestCase):
    def test_rotations_and_reversal(self):
        rng = np.random.default_rng(1212)
        for _ in range(40):
            x = rng.normal(size=(3, 3))
            a = np.linalg.norm(x, axis=1) + rng.random(3)
            r, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            u, e, terms = split(x, a)
            v, f, transformed = split(x[::-1] @ r, a[::-1])
            np.testing.assert_allclose(v, u[::-1] @ r, atol=1e-14)
            np.testing.assert_allclose(f, e[::-1], atol=1e-14)
            for key in terms:
                np.testing.assert_allclose(
                    transformed[key], -terms[key][::-1] @ r, atol=1e-14
                )

    def test_identical_directions_and_lengths(self):
        x = np.array([[1.0, 0, 0], [2.0, 0, 0], [4.0, 0, 0]])
        _, _, terms = split(x, x[:, 0])
        np.testing.assert_array_equal(terms["arc"], -np.diff(x, axis=0))
        np.testing.assert_array_equal(terms["direction"], 0.0)
        _, _, terms = split(np.eye(3), np.ones(3))
        np.testing.assert_array_equal(terms["arc"], 0.0)
        np.testing.assert_array_equal(terms["direction"], -np.diff(np.eye(3), axis=0))
        for xx, aa in [(x, np.ones(3)), (x * 0, np.ones(3)), (x, np.full(3, np.nan))]:
            with self.assertRaises(ValueError):
                split(xx, aa)

    def test_saved_reversal(self):
        item = measure()
        saved = json.loads((HERE / "return-direction.json").read_text())
        self.assertEqual(item["source_sha256"], saved["source_sha256"])
        pairs = item["algebraic_endpoint_dot_m2"]
        self.assertLess(pairs["arc_only"], 0.0)
        self.assertGreater(pairs["direction_only"], 0.0)
        self.assertLess(pairs["without_direction"], 0.0)
        for section in ("algebraic_endpoint_dot_m2", "symmetric_change_m2"):
            for key, value in item[section].items():
                np.testing.assert_allclose(
                    value, saved[section][key], rtol=1e-8, atol=1e-31
                )


if __name__ == "__main__":
    unittest.main()
