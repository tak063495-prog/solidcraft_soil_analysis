"""Native 75% benchmark controls, stage budgets, prescribed samples and prefix."""

import copy
import io
import json
import unittest

import numpy as np
from native_opening import LEVELS, inputs, setup
from opening_gate import CAP, GRID, STAGES, check_accepted, compare_prefix, stages


class Opening(unittest.TestCase):
    def test_only_amplitude_changes(self):
        for n in LEVELS:
            original, _ = inputs(n)
            trial, record = setup(n)
            self.assertEqual(record["level"], n)
            self.assertEqual(trial["stages"][1]["target_factor"], 0.75)
            trial["stages"][1]["target_factor"] = 1.0
            self.assertEqual(trial, original)

    def test_control_changes_only_the_slip_weight(self):
        for n in LEVELS:
            weighted, first = setup(n)
            control, second = setup(n, control=True)
            self.assertEqual(first, second)
            settings = weighted["settings"]["boundary_refinements"]["recontact"]
            self.assertIs(settings.pop("weight_closed_slip"), True)
            self.assertEqual(weighted, control)

    def test_prescribed_grid_and_native_cutbacks(self):
        grid = np.full((1, 32), 2.0)
        report = [{"last_accepted": 1 / 256, "accepted": 3}]
        entries = [
            [0, 1 / 1024, [0.5] * 32],
            [0, 1 / 512, [1.0] * 32],
            [0, 1 / 256, [2.0] * 32],
        ]

        def check(rows):
            buf = io.BytesIO(b"".join(json.dumps(r).encode() + b"\n" for r in rows))
            check_accepted(buf, report, 512, grid)

        check(entries)
        for index, key, value in (
            (0, 0, 1),
            (1, 1, 3 / 1024),
            (1, 2, [0.1] * 32),
            (2, 2, [2.1] * 32),
        ):
            rows = copy.deepcopy(entries)
            rows[index][key] = value
            with self.assertRaises(ValueError):
                check(rows)
        for rows in (entries[:-1], entries + entries[-1:]):
            with self.assertRaises(ValueError):
                check(rows)

    def test_stricter_budget_remains_visible_after_completion(self):
        data = {
            "seed_queries": 0,
            "arc_reviews": 0,
            "complete": True,
            "stop": None,
            "stages": [
                {
                    "stage": name,
                    "attempts": CAP,
                    "accepted": GRID,
                    "rejections": {"cut": CAP - GRID},
                    "last_accepted": 1.0,
                    "max_force": 1e-10,
                }
                for name in STAGES
            ],
        }
        self.assertTrue(stages(data)["within_cap"])
        first = data["stages"][0]
        first["attempts"] += 1
        with self.assertRaisesRegex(ValueError, "counts"):
            stages(data)
        first["rejections"]["cut"] += 1
        self.assertTrue(stages(data)["complete"])
        self.assertFalse(stages(data)["within_cap"])
        first["max_force"] = 1.001e-10
        with self.assertRaisesRegex(ValueError, "accepted"):
            stages(data)
        first["max_force"] = 0.0
        first["last_accepted"] = 0.5
        with self.assertRaisesRegex(ValueError, "counts"):
            stages(data)

    def test_prefix_comparison_requires_a_change_at_opening(self):
        class Sample:
            count = 2 * GRID + 1

            def __init__(self):
                self.meta = {"fields": {"u": {}}}
                self.u = np.zeros((self.count, 3))

            def grid(self, key, n):
                return self.u

        x, y = Sample(), Sample()
        with self.assertRaisesRegex(ValueError, "unchanged"):
            compare_prefix(x, y)
        y.u[-1, 0] = 1e-5
        self.assertEqual(compare_prefix(x, y), 2 * GRID)
        y.u[-2, 0] = 1e-12
        with self.assertRaisesRegex(ValueError, "pre-opening"):
            compare_prefix(x, y)
