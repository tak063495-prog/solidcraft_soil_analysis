import unittest

import numpy as np
from reload import ANCHOR, check_case, refine
from reload_audit import BEFORE, GRID, sensitivity, validate_prefix


class ReloadTests(unittest.TestCase):
    def test_activation(self):
        check_case()
        self.assertEqual(BEFORE, 5)
        for nl in (b"\n", b"\r\n"):
            before = nl.join((b"header", ANCHOR, b"tail"))
            result = refine(before)
            self.assertEqual(result.splitlines()[0], b"header")
            self.assertEqual(result.splitlines()[-1], b"tail")
            self.assertIn(b"if stage == 5", result)
            self.assertIn(b'.name(), "reload"', result)
            self.assertIn(b"2 * minimum", result)
            self.assertIn(b"(*count).max(floor)", result)
            with self.assertRaises(ValueError):
                refine(result)
        for other in (b"", ANCHOR * 2):
            with self.assertRaises(ValueError):
                refine(other)

    def test_prefix(self):
        record = {
            "complete": True,
            "fields": {str(i): {"first_changed_grid_index": None} for i in range(22)},
        }
        record["fields"]["0"]["first_changed_grid_index"] = BEFORE * GRID
        validate_prefix([b"a"], [b"a"], record)
        record["fields"]["0"]["first_changed_grid_index"] -= 1
        with self.assertRaisesRegex(ValueError, "field difference"):
            validate_prefix([b"a"], [b"a"], record)
        with self.assertRaisesRegex(ValueError, "attempt difference"):
            validate_prefix([b"a"], [b"b"], {"complete": False})

    def test_sensitivity_is_separate(self):
        values = np.zeros((3, 7 * GRID, 32))
        values[:, -2 * GRID :, 0] = np.array([2.0, 3.0, 2.0])[:, None]
        values[:, -GRID:, 0] += np.array([0.0, 0.5, 0.75])[:, None]
        untouched = values.copy()
        series = sensitivity(values)
        self.assertEqual(len(series), 5)
        self.assertLess(series[0]["cosine"], 0)
        self.assertAlmostEqual(series[-1]["cosine"], 1)
        self.assertEqual(series[-1]["observed_order"], 1.0)
        self.assertTrue(all("meets" not in m for m in series))
        np.testing.assert_array_equal(values, untouched)


if __name__ == "__main__":
    unittest.main()
