import copy
import unittest

from partition_audit import POINTS, baseline, directions, summarize_direction


class DirectionChecks(unittest.TestCase):
    def setUp(self):
        self.current = {
            "newton_iteration": 0,
            "relative_force_residual": 0.02,
            "maximum_material_partitions": 2,
        }
        self.following = {
            "newton_iteration": 1,
            "relative_force_residual": 0.01,
            "maximum_material_partitions": 6,
            "reason": "material_repartition_step",
        }
        self.proposal = {
            "event": "proposal",
            "iteration": 0,
            "alpha": 1.0,
            "maximum": 3,
            "limited": 0,
            "changed": 1,
            "current_at_peak": 2,
            "peak": 0,
            "needed_sum": POINTS + 2,
        }
        self.rows = [
            {
                "event": "direction",
                "iteration": 0,
                "before": 0.02,
                "max_abs": 0.002,
                "norm": 0.01,
                "current_max": 2,
                "allocated_max": 2,
                "current_sum": POINTS + 1,
                "allocated_sum": POINTS + 1,
            },
            self.proposal,
            {
                "event": "restart",
                "iteration": 0,
                "alpha": 1.0,
                "refreshed": 0.015,
                "trial": 0.01,
                "new_max": 6,
                "new_sum": POINTS + 5,
                "take": True,
            },
        ]

    def check(self, **kwargs):
        return summarize_direction(self.rows, self.current, self.following, **kwargs)

    def test_accept_and_retain(self):
        item = self.check()
        self.assertEqual((item["verdict"], item["taken_norm_m"]), ("step", 0.01))
        self.rows[2].update(take=False, trial=0.016)
        self.following.update(
            reason="material_repartition_retain", relative_force_residual=0.015
        )
        item = self.check()
        self.assertEqual((item["verdict"], item["taken_norm_m"]), ("retain", 0.0))

    def test_restart_requires_both_armijo_tests(self):
        for value, refreshed in ((0.016, 0.015), (0.021, 0.023), (0.014999, 0.015)):
            self.rows[2].update(trial=value, refreshed=refreshed)
            self.following.update(relative_force_residual=value)
            with self.assertRaisesRegex(ValueError, "decrease"):
                self.check()

    def test_cap_followed_by_backtrack(self):
        first = {**self.proposal, "maximum": 5, "limited": 1, "needed_sum": POINTS + 4}
        self.proposal.update(alpha=0.5)
        self.rows[-1].update(alpha=0.5)
        self.rows.insert(1, first)
        row = self.check()
        self.assertEqual(
            (row["capped"], row["evaluated"], row["taken_norm_m"]), (1, 1, 0.005)
        )
        first.update(maximum=4)
        with self.assertRaisesRegex(ValueError, "cap"):
            self.check()

    def test_shorter(self):
        self.rows[-1].update(take=False, trial=0.16)
        extra = {
            "event": "shorter",
            "iteration": 0,
            "alpha": 0.5,
            "covered": True,
            "trial": 0.01,
            "take": True,
            "maximum": 2,
            "needed_sum": POINTS + 2,
        }
        self.rows.append(extra)
        item = self.check(shorter=True)
        self.assertEqual((item["extra_candidates"], item["alpha"]), (1, 0.5))
        for changed in (
            {"take": False},
            {"trial": 0.018},
            {"alpha": 0.25},
            {"covered": False},
            {"maximum": 7},
            {"needed_sum": POINTS + 6},
        ):
            self.rows[-1] = extra | changed
            with self.assertRaises(ValueError):
                self.check(shorter=True)

    def test_all_shorter_fail(self):
        self.rows[-1].update(take=False, trial=0.16)
        self.following.update(
            reason="material_repartition_retain", relative_force_residual=0.015
        )
        for n in range(1, 16):
            self.rows.append(
                {
                    "event": "shorter",
                    "iteration": 0,
                    "alpha": 2.0**-n,
                    "covered": True,
                    "trial": 0.017,
                    "take": False,
                    "maximum": 2,
                    "needed_sum": POINTS + 2,
                }
            )
        self.assertEqual(self.check(shorter=True)["evaluated"], 16)
        self.rows.pop()
        with self.assertRaises(ValueError):
            self.check(shorter=True)

    def test_line_search_budget(self):
        self.following = None
        self.rows = self.rows[:1]
        for i in range(16):
            p = {**self.proposal, "alpha": 2.0**-i, "changed": 0, "maximum": 2}
            self.rows.extend(
                (
                    p,
                    {
                        "event": "search",
                        "iteration": 0,
                        "alpha": p["alpha"],
                        "trial": 1.0,
                        "take": False,
                    },
                )
            )
        self.assertEqual(self.check()["verdict"], "exhausted")
        self.rows.pop()
        with self.assertRaisesRegex(ValueError, "missing evaluation"):
            self.check()

    def test_broken_links(self):
        original = copy.deepcopy(self.rows)
        for change in (
            {"alpha": 0.25},
            {"iteration": 1},
            {"maximum": 9},
            {"limited": 2},
            {"peak": POINTS},
        ):
            self.rows = copy.deepcopy(original)
            self.rows[1].update(change)
            with self.assertRaises(ValueError):
                self.check()
        self.rows = original
        self.following.update(relative_force_residual=1e-4)
        with self.assertRaisesRegex(ValueError, "different next"):
            self.check()

    def test_reference(self):
        rows = baseline()
        self.assertEqual(len(rows), 43)
        self.assertEqual(rows[-1]["kind"], "rejected")
        with self.assertRaisesRegex(ValueError, "missing direction"):
            directions(rows, [])
