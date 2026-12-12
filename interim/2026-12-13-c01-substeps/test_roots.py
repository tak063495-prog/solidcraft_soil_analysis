import math
import unittest

from roots_audit import crossings, predict


class TestClosing(unittest.TestCase):
    def setUp(self):
        self.row = {
            "accepted": False,
            "rolled_back": True,
            "path": {
                "masks": [1, 0, 0],
                "closing": [[0, [2.25, -0.25, -1.25]]],
                "event": [0.375, 0],
                "rejected": True,
                "next": 0.375,
            },
            "to": 1.0,
        }
        self.row["from"] = 0.0

    def test_piecewise_linear(self):
        self.assertEqual(predict([2.25, -0.25, -1.25]), (0.375, "linear"))
        self.assertEqual(predict([3.75, 0.75, -0.75]), (0.625, "linear"))
        self.assertEqual(predict([0.25, -0.75, -1.75]), (0.125, "linear"))

    def test_two_crossings(self):
        alpha, branch = predict([0.375, -0.375, 0.875])
        self.assertEqual(branch, "quadratic")
        self.assertAlmostEqual(alpha, 0.125, 14)
        alpha, branch = predict([-0.375, 0.375, -0.875])
        self.assertEqual(branch, "quadratic")
        self.assertAlmostEqual(alpha, 0.75, 14)

    def test_zeros_fallback(self):
        for gap in [[1, 0, -1], [1, 0, 1], [1, -1, -1], [0.5, 1, -1], [1, 0.75, -1]]:
            t, which = predict(gap)
            self.assertEqual(which, "quadratic")
            self.assertTrue(0 <= t <= 1)

    def test_invalid_signs(self):
        for gap in [[1, 1, 1], [0, 0, 0], [0, 1, 2], [0, 1, math.nan]]:
            with self.assertRaises(ValueError):
                predict(gap)

    def test_strict_guard(self):
        row = self.row
        row.update(accepted=True, rolled_back=False)
        row["path"].update(event=None, rejected=False)
        self.assertFalse(crossings(row, 0.375)[0]["candidate"])
        with self.assertRaisesRegex(ValueError, "unresolved"):
            crossings(row, math.nextafter(0.375, 0))

    def test_predicted_event_and_late_retry(self):
        self.assertTrue(crossings(self.row, 0.1)[0]["candidate"])
        self.row["path"]["next"] = 0.5
        with self.assertRaisesRegex(ValueError, "unresolved"):
            crossings(self.row, 0.1)
        self.row["path"].update(next=0.25, event=[0.5, 0])
        with self.assertRaisesRegex(ValueError, "unresolved"):
            crossings(self.row, 0.1)

    def test_other_earlier_event(self):
        self.row["path"].update(next=0.25, event=[0.25, 18])
        self.assertEqual(crossings(self.row, 0.1)[0]["predicted"], 0.375)
        self.row["rolled_back"] = False
        with self.assertRaisesRegex(ValueError, "unresolved"):
            crossings(self.row, 0.1)

    def test_open_masks(self):
        for m in [[1, 0, 1], [3, 0, 0], [0, 1, 0], [2**32, 0, 0]]:
            self.row["path"]["masks"] = m
            with self.assertRaises(ValueError):
                crossings(self.row, 0.1)

    def test_missing_history(self):
        self.row["path"] = None
        self.assertEqual(crossings(self.row, 0.1), [])
        self.row["accepted"] = True
        with self.assertRaisesRegex(ValueError, "missing"):
            crossings(self.row, 0.1)


if __name__ == "__main__":
    unittest.main()
