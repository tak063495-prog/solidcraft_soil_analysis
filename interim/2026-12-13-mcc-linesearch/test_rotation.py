import json
import unittest

import numpy as np
from rotation import HERE, ROTATIONS, transform


class RotationChecks(unittest.TestCase):
    def test_engineering_shear_and_virtual_work(self):
        q = ROTATIONS["oblique"]
        s, e = transform(q, False), transform(q, True)
        np.testing.assert_allclose(s.T @ e, np.eye(6), rtol=0, atol=2e-15)
        np.testing.assert_allclose(
            transform(q.T, True) @ e, np.eye(6), rtol=0, atol=2e-15
        )
        np.testing.assert_allclose(
            s @ [1, 1, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0], rtol=0, atol=2e-15
        )
        # Unit engineering gamma_xy means E_xy=E_yx=1/2.
        np.testing.assert_allclose(
            e[:, 3], np.array([2, 2, -4, 5, 2, -2]) / 9, atol=2e-15
        )
        self.assertFalse(np.allclose(s, e))
        c = np.arange(36).reshape(6, 6)
        x = np.array([8, -1, 1, 4, -1, 3])
        np.testing.assert_allclose(
            (s @ c @ s.T) @ (e @ x), s @ (c @ x), rtol=1e-13, atol=1e-13
        )

    def test_reject_change_of_scale_and_reflection(self):
        for matrix in (np.diag([1.0, 1.0, -1.0]), 2 * np.eye(3), np.ones((2, 2))):
            with self.assertRaises(ValueError):
                transform(matrix, True)

    def test_saved_results_keep_all_failures(self):
        summary = json.loads((HERE / "rotation.json").read_bytes())
        self.assertEqual(
            summary["rotations"], {k: r.tolist() for k, r in ROTATIONS.items()}
        )
        total = 0
        for key, count in (("P9", 848), ("P20", 8)):
            for f in ("1", "16"):
                failed = 112 if key == "P9" and f == "1" else 0
                for label in ROTATIONS:
                    row = summary[key][f][label]
                    total += row["total"]
                    self.assertEqual(
                        (row["total"], row["both_success"], row["both_failed"]),
                        (count, count - failed, failed),
                    )
                    self.assertEqual(row["changed"], [])
                    self.assertEqual(row["plastic_count_changes"], [])
                    for name, item in row["maxima"].items():
                        self.assertLess(
                            item["relative"],
                            3e-11 if name == "plastic_increment" else 1e-12,
                        )
        self.assertEqual(total, 3424)
