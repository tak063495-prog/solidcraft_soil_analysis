"""Reversible material partitions must never change the accepted prefix or tolerance."""

import unittest

from guard500_audit import (
    END,
    STEP,
    decisions,
    normalized,
    reference,
    stats,
    verify_group,
)


class Guard500Tests(unittest.TestCase):
    def setUp(self):
        self.control = reference()[26:]
        self.old, self.linear, self.following = self.control[71:74]
        self.before = self.old["relative_force_residual"]
        self.test = {
            "kind": "guard",
            "iteration": 0,
            "alpha": 1.0,
            "before": self.before,
            "refreshed": self.before * 2,
            "trial": self.before * 1.1,
            "take": False,
            "peak": 8,
        }
        self.shorter = self.test | {
            "alpha": 0.5,
            "trial": self.before * 0.75,
            "take": True,
            "peak": 4,
        }
        self.after = self.following | {
            "relative_force_residual": self.shorter["trial"],
            "reason": STEP,
            "maximum_material_partitions": 4,
        }

    def verify(self, group, new=None):
        verify_group(self.old, self.linear, group, self.after if new is None else new)

    def test_original_path(self):
        control = stats(self.control[70:], 0.4375)
        self.assertEqual(control["progress"], END)
        self.assertEqual(control["gmres"], 16151)
        self.assertEqual(control["rejected_gmres"], 9896)
        self.assertEqual([t["partitions"] for t in control["trials"]], [3510, 4, 4])

    def test_verify_both_residuals(self):
        self.verify([self.test, self.shorter])
        # A smaller value on the enlarged partition can still exceed the old norm.
        for change in (
            {"take": True},
            {"before": self.before * 1.5},
            {"alpha": 0.75},
            {"refreshed": float("inf")},
            {"trial": float("nan")},
            {"peak": 1},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.verify([self.test | change, self.shorter])
        for change in (
            {"trial": None},
            {"refreshed": self.before * 0.6},
            {"refreshed": 1e-8},
            {"alpha": 0.25},
            {"trial": self.before * (1 - 0.5e-4)},
            {"iteration": 1},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.verify([self.test, self.shorter | change])

    def test_restore_or_confirm(self):
        rolled_back = self.after | {
            "reason": None,
            "maximum_material_partitions": self.old["maximum_material_partitions"],
        }
        self.verify([self.test], rolled_back)
        self.verify([self.test | {"trial": None}], rolled_back)
        with self.assertRaisesRegex(ValueError, "unrestored"):
            self.verify([self.test], rolled_back | {"maximum_material_partitions": 8})
        with self.assertRaisesRegex(ValueError, "unconfirmed"):
            self.verify([self.test, self.shorter], rolled_back)
        with self.assertRaisesRegex(ValueError, "unconfirmed"):
            self.verify(
                [self.test, self.shorter], self.after | {"relative_force_residual": 0}
            )
        with self.assertRaisesRegex(ValueError, "missing Newton"):
            self.verify(
                [self.test, self.shorter], {"kind": "rejected", "progress": END}
            )

    def test_time_is_the_only_ignored_change(self):
        trace = self.control[:73] + [self.test, self.shorter, self.after]
        trace[72] = self.linear | {
            "linear_solve": self.linear["linear_solve"] | {"elapsed_seconds": 1000}
        }
        body, checks = decisions(trace, self.control)
        self.assertEqual(len(checks), 2)
        self.assertEqual(normalized(body[72]), normalized(self.linear))
        with self.assertRaisesRegex(ValueError, "incomplete"):
            decisions(trace[:-1], self.control)
        with self.assertRaisesRegex(ValueError, "unrecorded"):
            decisions(trace[:73] + [self.after], self.control)
        trace[72]["linear_solve"]["iterations"] += 1
        with self.assertRaisesRegex(ValueError, "different path"):
            decisions(trace, self.control)


    def test_saved_replay(self):
        import gzip
        import json
        from pathlib import Path

        from guard500_audit import compare

        path = Path(__file__).with_name("guard500-evidence")
        saved = json.loads((path / "summary.json").read_bytes())
        build = json.loads((path / "build.json").read_bytes())
        raw = gzip.decompress((path / "guard.jsonl.gz").read_bytes())
        trace = [json.loads(line) for line in raw.splitlines()]
        result = compare(trace, self.control, build["binary"], trace[0]["settings"])
        fields = saved.pop("fields")
        self.assertEqual(result, saved)
        self.assertTrue(result["matched"])
        self.assertEqual(result["trial"]["gmres"], 13827)
        self.assertEqual(result["trial"]["trials"][0]["verdict"], "lineSearch")
        self.assertEqual(result["trial"]["trials"][0]["partitions"], 4)
        self.assertEqual(fields["last_return"]["mismatches"], 1)
        self.assertEqual(fields["last_return"]["first_index"], 33321)
        trace[-1]["progress"] = 1
        with self.assertRaisesRegex(ValueError, "inconsistent end"):
            compare(trace, self.control, build["binary"], trace[0]["settings"])
