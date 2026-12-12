"""Regression checks for the fixed-budget C-01 experiment."""

from copy import deepcopy
import math
from pathlib import Path
import unittest

import numpy as np
from balance import LIMITS, enforce
from endpoint_impact import aligned, compare_schedule

from uniform import read, original, path_case, PIECES, LEVELS, ROUTES
from assess import check_stage, score, metric, SLIP, GRID, STAGES, Fields


def row(left, right, accepted):
    return {
        "stage": "shear",
        "from": left,
        "to": right,
        "residual": 1e-10,
        "accepted": accepted,
        "reason": "ok" if accepted else "cutback",
        "rolled_back": not accepted,
        "path": {
            "slip_budget": SLIP,
            "work_budget": 0.01 / GRID**2,
            "slip": SLIP if accepted else 2 * SLIP,
            "work": 0.0,
            "midpoint": left + (right - left) * 0.5,
            "rejected": not accepted,
            "rebalance": [1e-9, None, None],
        },
    }


class TrialAudit(unittest.TestCase):
    def test_local_step_refinement_only_changes_the_floor(self):
        from uniform import level_dir, run

        for route in ROUTES:
            for n in LEVELS:
                paired = path_case(route, n, refine_local=True)
                d = paired["joint_system"]["global_step_control"]["path_error"]
                self.assertEqual(
                    d["minimum_contact_substeps"], {256: 8, 512: 16, 1024: 32}[n]
                )
                d["minimum_contact_substeps"] = PIECES
                self.assertEqual(paired, path_case(route, n))
                self.assertEqual(
                    level_dir(Path("."), route, n, True)
                    == level_dir(Path("."), route, n, False),
                    n == 1024,
                )
            with self.assertRaisesRegex(ValueError, "reuse"):
                run(Path("."), route, 1024, refine_local=True)

    def setUp(self):
        self.rows = [
            row(0.0, 1 / GRID, False),
            row(0.0, 0.5 / GRID, True),
            row(0.5 / GRID, 1 / GRID, True),
        ]
        self.data = dict(
            stage="shear",
            accepted=2,
            attempts=3,
            last_accepted=1 / GRID,
            max_force=1e-10,
            rejections={"cutback": 1},
            reequilibrated_coarse_mid_fine=[3, 0, 0],
        )

    def check(self):
        return check_stage("shear", self.data, self.rows, GRID)

    def test_only_local_partition_changes(self):
        for route in ROUTES:
            for n in LEVELS:
                case = path_case(route, n)
                c = case["joint_system"]["global_step_control"]["path_error"]
                self.assertEqual(c["slip_scale_m"] / n**2, SLIP)
                self.assertEqual(c["minimum_contact_substeps"], PIECES)
                self.assertNotIn("contact_history_bisection", c)
                c.update(minimum_contact_substeps=4, contact_history_bisection=True)
                self.assertEqual(case, read(original(route, n)))

    def test_inclusive_limits(self):
        report, times = self.check()
        self.assertEqual(times, [0.5 / GRID, 1 / GRID])
        self.assertEqual(report["max_slip_ratio"], 1.0)
        self.assertEqual(report["max_work_ratio"], 0.0)

    def test_rejection_must_leave_same_parent(self):
        self.rows[0]["rolled_back"] = False
        with self.assertRaisesRegex(ValueError, "rollback"):
            self.check()
        self.rows[0]["rolled_back"] = True
        self.rows[1]["from"] = 0.125 / GRID
        with self.assertRaisesRegex(ValueError, "parent"):
            self.check()

    def test_checks_every_budget_and_acceptance(self):
        before = deepcopy(self.rows)
        for field, value in (
            ("slip", math.nextafter(SLIP, math.inf)),
            ("work", math.nextafter(0.01 / GRID**2, math.inf)),
            ("work_budget", 0.02 / GRID**2),
            ("slip_budget", SLIP * 2),
            ("rejected", True),
            ("midpoint", 0.6 / GRID),
        ):
            with self.subTest(field=field):
                self.rows = deepcopy(before)
                self.rows[2]["path"][field] = value
                with self.assertRaises(ValueError):
                    self.check()
        self.rows = before
        self.rows[1]["residual"] = math.nextafter(1e-10, math.inf)
        with self.assertRaisesRegex(ValueError, "force"):
            self.check()

    def test_no_omitted_grid_or_extra_proposal(self):
        self.rows[2] = row(0.5 / GRID, 2 / GRID, True)
        self.data["last_accepted"] = 2 / GRID
        with self.assertRaisesRegex(ValueError, "coordinate"):
            self.check()
        self.rows = self.rows[:1] * 1788
        self.data["attempts"] = 1788
        with self.assertRaisesRegex(ValueError, "attempt count"):
            self.check()


class Series:
    def __init__(self, names, count):
        self.count = count
        self.meta = {"fields": dict.fromkeys(names)}

    def grid(self, field, n):
        return np.zeros((self.count, 3))


class Gate(unittest.TestCase):
    def test_reload_roundoff_is_not_allowed_in_earlier_frames(self):
        class Shifted(Series):
            def __init__(self, index):
                super().__init__(["u", "contact_status"], 7 * GRID)
                self.index = index

            def grid(self, field, n):
                result = super().grid(field, n)
                result[self.index, 0] = 1.0 if field == "contact_status" else 1e-18
                return result

        base = Series(["u", "contact_status"], 7 * GRID)
        with self.assertRaisesRegex(ValueError, "pre-endpoint"):
            aligned(base, Shifted(6 * GRID - 2))
        result = aligned(base, Shifted(6 * GRID - 1))
        self.assertEqual(result["u"]["peak_at_reload_endpoint"], 1e-18)
        self.assertEqual(result["u"]["peak_in_return"], 0.0)
        self.assertEqual(result["contact_status"]["changed_components"], 1)
        self.assertEqual(
            aligned(base, Shifted(-1))["u"]["peak_at_return_endpoint"], 1e-18
        )

    def test_schedule_coordinates_and_decisions(self):
        a = [("s", 0, 0.25, False, "error"), ("s", 0, 0.125, True, "ok")]
        self.assertEqual(compare_schedule(a, a)["changed_intervals"], 0)
        b = [("s", 0.0625, 0.25, False, "error"), a[-1]]
        row = compare_schedule(a, b)
        self.assertTrue(row["same_decisions"])
        self.assertEqual(row["max_coordinate_change"], 0.0625)
        self.assertEqual(row["changed_intervals"], 1)
        self.assertEqual(row["changed_stages"], ["s"])
        for other in [a[:-1], [a[0], a[0]], [a[0], ("s", 0, 0.125, True, "changed")]]:
            self.assertEqual(compare_schedule(a, other), {"same_decisions": False})

    def test_all_independent_limits_are_required(self):
        enforce(LIMITS.copy())
        for key, limit in LIMITS.items():
            for bad in (-1.0, math.nextafter(limit, math.inf), float("nan")):
                with self.subTest(key=key, value=bad), self.assertRaises(ValueError):
                    enforce(LIMITS | {key: bad})
            with self.assertRaises(ValueError):
                enforce({k: v for k, v in LIMITS.items() if k != key})

    def test_common_prefix_can_never_pass_full_domain_gate(self):
        names = Fields(Path("."), GRID, "native").shapes
        full = GRID * len(STAGES)
        complete = Series(names, full)
        short = Series(names, full - 1)
        self.assertTrue(score([complete] * 3)["finite_three_level_gate"])
        partial = score([complete, short, complete])
        self.assertEqual(partial["meets_on_prefix"], 22)
        self.assertFalse(partial["finite_three_level_gate"])
        with self.assertRaisesRegex(ValueError, "missing fields"):
            score([complete, Series(list(names)[:-1], full), complete])

    def test_both_order_and_direction_required(self):
        a, b, c = map(np.array, ([3.0], [1.0], [0.0]))
        self.assertTrue(metric("plastic_slip", a, b, c)["meets"])
        self.assertFalse(metric("plastic_slip", c, b, a)["meets"])
        self.assertFalse(metric("plastic_slip", -a, b, c)["meets"])
        self.assertFalse(metric("plastic_slip", a, b, b)["meets"])
        self.assertTrue(metric("plastic_slip", a, a, a)["meets"])
        self.assertFalse(metric("contact_status", a, b, c)["meets"])
        self.assertFalse(metric("material_return", b, b, c)["meets"])
        with self.assertRaises(ValueError):
            metric("u", a, b, np.array([np.nan]))
