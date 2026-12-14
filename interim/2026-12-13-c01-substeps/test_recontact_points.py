"""Independent consistency checks for the 32 contributions to each work product."""

import copy
import unittest

import numpy as np
from point_view import MIDDLE, PAGE, block, build
from recontact_points import CARRY, GRID, OUT, POINTS, by_point, check_terms, read, sha
from recontact_windows import study


class PointProducts(unittest.TestCase):
    def test_signed_view_matches_direction(self):
        page = PAGE.read_bytes()
        self.assertEqual(page, build(MIDDLE.is_file()))
        study = read(CARRY)["trial"]
        study["stages"]["reverse"]["cumulative"]["cosine"] *= -1
        with self.assertRaisesRegex(ValueError, "different direction"):
            block([24, 48, 96], read(OUT)["doubled"], study, {})

    def test_mixed_products_in_both_directions(self):
        start = np.zeros((3, 1, POINTS), dtype=object)
        start[:, :, 0] = [[0], [2], [5]]
        values = np.repeat(start, GRID, axis=1)
        values[:, :, 0] += np.array([7, 10, 2])[:, None].astype(object)
        # Refinement differences are 2, 3 before, 3, -8 after, 5, -5 together.
        expected = {
            "dot_numerator": str(-25 * GRID),
            "terms": {
                "carried": str(6 * GRID),
                "mixed": str(-7 * GRID),
                "added": str(-24 * GRID),
            },
        }
        result = by_point(start, values, expected)
        self.assertEqual(result["negative_samples"], [GRID] + [0] * (POINTS - 1))
        self.assertEqual(int(result["mixed"][0]), -7 * GRID)
        with self.assertRaisesRegex(ValueError, "different mixed"):
            by_point(
                start,
                values,
                {**expected, "terms": {**expected["terms"], "mixed": "0"}},
            )
        with self.assertRaisesRegex(ValueError, "different total"):
            by_point(start, values, {**expected, "dot_numerator": "0"})
        with self.assertRaisesRegex(ValueError, "wrong history"):
            by_point(start, values[:, :-1], expected)

    def test_not_a_single_adverse_contact(self):
        values = read(OUT)
        self.assertEqual(sha(CARRY), values["carry_sha256"])
        for case, key, negative, counts in (
            ("baseline", "baseline", [0, 0, 4], [1285, 771, 2064]),
            ("doubled", "trial", [32, 32, 32], [7400, 7842, 8186]),
        ):
            run = values[case]
            check_terms(run, read(CARRY)[key])
            rows = run["stages"].values()
            self.assertEqual(
                [sum(int(x) < 0 for x in r["total"]) for r in rows], negative
            )
            self.assertEqual([sum(r["negative_samples"]) for r in rows], counts)

    def test_corruption_in_one_contact_does_not_cancel_another(self):
        data = read(OUT)["doubled"]
        reference = read(CARRY)["trial"]
        for field, reason in (
            ("total", "different total"),
            ("negative_samples", "wrong sign count"),
            ("carried", "changed carry"),
        ):
            run = copy.deepcopy(data)
            numbers = run["stages"]["return"][field]
            if field == "negative_samples":
                numbers[0] = 0
            else:
                numbers[0] = str(int(numbers[0]) - 1)
                numbers[1] = str(int(numbers[1]) + 1)
            with self.assertRaisesRegex(ValueError, reason):
                check_terms(run, reference)
        with self.assertRaisesRegex(ValueError, "requires full opening"):
            study(None, None, True, mid=True)
