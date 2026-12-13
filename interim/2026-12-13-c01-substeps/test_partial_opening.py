"""Keep partial opening, contact observations and resolution judgments separate."""

import unittest

import numpy as np
from native_opening import LEVELS, PARTIAL, setup
from opening_gate import GRID, STAGES, contact_summary, evaluate
from partial_overlap import samples


class PartialOpening(unittest.TestCase):
    def test_common_factors(self):
        matches = list(samples())
        self.assertEqual(
            [(x, y) for x, y, _, _ in matches], [(3, 64), (6, 128), (9, 192), (12, 256)]
        )
        self.assertEqual(matches[-1][2:], (PARTIAL, PARTIAL))
        self.assertEqual(sum(a == b for _, _, a, b in matches), 3)

    def test_two_routes_per_level(self):
        for n in LEVELS:
            full, parent = setup(n)
            case, stamp = setup(n, partial=True)
            other, control = setup(n, partial=True, control=True)
            self.assertEqual(stamp, parent)
            self.assertEqual(control, parent)
            self.assertNotIn(
                "weight_closed_slip",
                other["settings"]["boundary_refinements"]["recontact"],
            )
            other["settings"]["boundary_refinements"]["recontact"][
                "weight_closed_slip"
            ] = True
            self.assertEqual(case, other)
            first = full["stages"][0]["target_factor"]
            expected = first + (full["stages"][1]["target_factor"] - first) * (
                12 / GRID
            )
            self.assertEqual(PARTIAL, expected)
            full["stages"][1]["target_factor"] = expected
            self.assertEqual(case, full)

    def setUp(self):
        self.status = np.ones((len(STAGES) * GRID, 32), dtype=int)
        self.end = STAGES.index("recontact") * GRID
        self.status[self.end - 3 : self.end + 7, :12] = 0
        self.status[self.end + 6, 16:] = 2

    def test_partial_transition(self):
        r = contact_summary(self.status)
        self.assertEqual(r["open"]["first_partial"], GRID - 2)
        self.assertIsNone(r["open"]["first_all_open"])
        self.assertEqual(r["open"]["open_at_end"], 12)
        self.assertEqual(r["recontact"]["first_all_closed"], 8)
        self.assertEqual(r["recontact"]["open_at_end"], 0)

    def test_stop_before_endpoint(self):
        for end in (0, self.end - 1):
            r = contact_summary(self.status[:end])
            self.assertIsNone(r["open"]["open_at_end"])
            self.assertIsNone(r["recontact"]["open_at_end"])

    def test_bad_contact_codes_or_count(self):
        self.status[0, 0] = 3
        for data in (self.status, self.status[:, 1:], self.status[:, 0]):
            with self.assertRaises(ValueError):
                contact_summary(data)

    def test_full_separation_is_observed_not_forced(self):
        self.status[self.end - 1] = 0
        r = contact_summary(self.status)
        row = {"complete": True, "within_cap": True, "contact": r}
        report = evaluate({"256": row}, [None], partial=True)
        self.assertFalse(report["all_endpoints_partial"])
        self.assertIsNone(report["passed"])
        self.assertEqual(r["open"]["first_all_open"], GRID)
        self.assertEqual(report["opening"], PARTIAL)
