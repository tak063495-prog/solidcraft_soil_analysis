import copy
import math
import unittest

from closure import classify
from combined import check_pair


class ClosureWidth(unittest.TestCase):
    def setUp(self):
        self.n = 1024
        self.limit = 1 / (64 * self.n)
        self.row = {
            "accepted": True,
            "from": 0.0,
            "to": self.limit,
            "rolled_back": False,
            "path": {
                "masks": [1, 0, 0],
                "closure": False,
                "next": None,
                "rejected": False,
                "event": None,
                "slip": 1e-12,
                "slip_budget": 1e-10,
                "work": 0.0,
                "work_budget": 1e-8,
            },
        }

    def test_combined_comparison_does_not_mix_cases(self):
        current = dict(input_sha256="refined", source_sha256="source")
        fixed = dict(input_sha256="fixed", source_sha256="source")
        check_pair(current, fixed, current.copy())
        with self.assertRaisesRegex(ValueError, "unmatched closure input"):
            check_pair(current, fixed, fixed)
        with self.assertRaisesRegex(ValueError, "different path source"):
            check_pair(current, dict(fixed, source_sha256="other"), current.copy())

    def test_width_at_limit_and_next_float(self):
        self.assertEqual(classify(self.row, self.n), (1, False))
        self.row["to"] = math.nextafter(self.limit, math.inf)
        with self.assertRaisesRegex(ValueError, "wide crossing"):
            classify(self.row, self.n)

    def test_masks_cover_both_half_steps_including_point_31(self):
        for masks, points in (
            ([1, 1, 0], 1),
            ([0, 1, 1], 0),
            ([1, 0, 1], 1),
            ([1, 2**31, 0], 2),
            ([2**32 - 1, 0, 0], 32),
        ):
            self.row["path"]["masks"] = masks
            self.assertEqual(classify(self.row, self.n), (points, False))
        self.row["path"]["masks"] = [2**32, 0, 0]
        with self.assertRaisesRegex(ValueError, "mask"):
            classify(self.row, self.n)

    def test_never_count_prior_rejection_as_extra(self):
        self.row.update(accepted=False, rolled_back=True, to=self.limit * 2)
        self.row["path"].update(closure=True, rejected=True, next=self.limit)
        self.assertEqual(classify(self.row, self.n), (1, True))
        for change in (
            dict(event=[0.5, 4]),
            dict(work=1e-5),
            dict(slip=1e-8),
            dict(next=0.0),
            dict(rejected=False),
            dict(masks=[0, 1, 1]),
        ):
            test = copy.deepcopy(self.row)
            test["path"].update(change)
            with self.assertRaisesRegex(ValueError, "extra cutback"):
                classify(test, self.n)
        self.row["path"].update(closure=False, event=[0.5, 4])
        self.assertEqual(classify(self.row, self.n), (1, False))
