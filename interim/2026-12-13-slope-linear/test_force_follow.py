import copy
import gzip
import json
import unittest

from compare import load
from experiment import HERE
from force_follow_audit import inspect
from force_follow_path import saved, verify_step
from force_gravity import PARENT

ROOT = HERE / "native-follow"


def trace(name):
    return [
        json.loads(line)
        for line in gzip.decompress(
            (ROOT / f"{name}.jsonl.gz").read_bytes()
        ).splitlines()
    ]


class FollowTests(unittest.TestCase):
    def test_offline_report(self):
        from force_follow_view import PAGE, bundle, render

        self.assertEqual(PAGE.read_bytes(), render())
        values = bundle()
        self.assertEqual(len(values["rows"]), 5)
        self.assertEqual(len(values["csv"].splitlines()), 6)
        self.assertIsNone(values["rows"][-1]["after"])
        switch = values["rows"][2]
        self.assertEqual(switch["divisor"], 112)
        self.assertTrue(switch["before"] > 1e-8 >= switch["after"])

    def test_follow_archive(self):
        log = trace("follow")
        build = {"binary": log[0]["binary"]}
        points = {d: saved(d).tobytes() for d in (256, 128)}
        points.update(
            {
                d: gzip.decompress((ROOT / f"point-{d}.bin.gz").read_bytes())
                for d in (112, 96)
            }
        )
        summary = inspect(log, points, build)
        self.assertEqual(summary, load(ROOT / "summary.json"))
        self.assertEqual(
            [item["passed"] for item in summary["trials"]], [True, True, True, False]
        )
        self.assertEqual([item["updates"] for item in summary["trials"]], [0, 0, 4, 4])
        replay = trace("replay")
        final = [r for r in replay if r.get("mode") == 5]
        for r, x in zip(final, summary["trials"], strict=True):
            self.assertEqual(r["force"], x["corrected"])
            self.assertEqual(r["step"], x["step"])
            self.assertEqual(verify_step(r, x["base"], x["gravity"]), x["passed"])
        self.assertFalse(replay[-1]["accepted"])
        self.assertEqual(replay[-1]["progress"], PARENT)
        self.assertEqual(replay[-1]["state"], log[0]["parent"])
        for kind, key, value in (
            ("line", "take", False),
            ("final", "passed", False),
            ("stage", "from", 1.0),
            ("outcome", "accepted", True),
            ("iterate", "iteration", 5),
            ("newton", "relative_force_residual", 0.0),
        ):
            bad = copy.deepcopy(log)
            next(v for v in bad if v["kind"] == kind)[key] = value
            with self.assertRaises(ValueError):
                inspect(bad, points, build)
        points[112] = saved(112).tobytes()
        with self.assertRaisesRegex(ValueError, "endpoint"):
            inspect(log, points, build)

    def test_failed_step_does_not_advance(self):
        log = trace("replay")
        row = next(r for r in log if r.get("mode") == 5 and r["trial_zero"] is None)
        self.assertFalse(verify_step(row, row["from"], row["gravity"]))
        for key, value in (
            ("strain", 0),
            ("mode", 4),
            ("force", 1e-8),
            ("from", PARENT),
        ):
            with self.assertRaises(ValueError):
                verify_step(row | {key: value}, row["from"], row["gravity"])


if __name__ == "__main__":
    unittest.main()
