import copy
import gzip
import json
import unittest

import numpy as np
from compare import load
from experiment import HERE
from force_amplitude import coordinates, direction, winner
from force_amplitude_audit import inspect
from force_mixing import Mixer


def read_log(folder, name):
    return [
        json.loads(row)
        for row in gzip.decompress(
            (folder / f"{name}.jsonl.gz").read_bytes()
        ).splitlines()
    ]


def evidence(case):
    folder = HERE / ("native-" + case)
    trace = read_log(folder, "trace")
    report = load(folder / "summary.json")
    points = {0: coordinates()[1][96].tobytes()}
    for row in report["points"]:
        nm = row["nm"]
        if nm:
            points[nm] = gzip.decompress((folder / f"shift-{nm}.bin.gz").read_bytes())
    return report, trace, points


class AmplitudeTests(unittest.TestCase):
    def test_same_state(self):
        previous = {}
        for case in ("amplitude", "mixed", "negative", "resumed"):
            report, trace, points = evidence(case)
            self.assertEqual(inspect(trace, points, trace[0]["binary"]), report)
            self.assertFalse(report["pending"])
            self.assertEqual(report["passed"], case == "resumed")
            replay = read_log(HERE / ("native-" + case), "replay")
            self.assertEqual(replay[-2:], trace[-2:])
            samples = [r for r in replay if r.get("mode") == 3]
            for record, item in zip(samples, report["points"], strict=True):
                for key in ("step", "force"):
                    self.assertEqual(record[key], item[key])
                self.assertEqual(record["from"], report["from"])
                self.assertEqual(record["gravity"], report["target"])
                if case == "amplitude":
                    previous[item["nm"]] = item
                if case == "resumed" and item["nm"]:
                    old = previous[item["nm"]]
                    self.assertEqual(old["status"], "iteration_limit")
                    self.assertEqual(old["step"], item["initial"])
            if report["passed"]:
                self.assertEqual(report["best_nm"], -1000)
                self.assertLess(report["strain"], 0.05)
                self.assertLess(winner(report["points"])["force"], 1e-8)
                self.assertLess(previous[-1000]["force"], 1e-8)
                self.assertGreater(previous[-1000]["transverse"], 1e-10)

    def test_modified_trace(self):
        _, log, raw = evidence("resumed")
        for kind, key, value in (
            ("best", "passed", False),
            ("measured", "force", 0),
            ("response", "id", 2),
            ("outcome", "progress", 1.0),
            ("iterate", "iteration", 31),
            ("newton", "newton_iteration", 4),
            ("mix", "take", None),
        ):
            bad = copy.deepcopy(log)
            next(r for r in bad if r["kind"] == kind)[key] = value
            with self.assertRaises(ValueError):
                inspect(bad, raw, log[0]["binary"])
        with self.assertRaises(ValueError):
            inspect(log, raw | {-1000: raw[0]}, log[0]["binary"])

    def test_weak_direction(self):
        a = np.zeros(2)
        axis = np.array([0.0, 1.0])
        np.testing.assert_array_equal(
            direction(a, np.array([2.0, 4.0]), axis), [0.5, 1.0]
        )
        with self.assertRaises(ValueError):
            direction(a, -axis, axis)

    def test_mix_keeps_the_prescribed_coordinate(self):
        x = np.array([1.0, 7.0])
        trial = np.array([0.7, 7.0])
        axis = np.array([0.0, 1.0])
        guess = Mixer()(x, np.array([1.0, -8.0]), trial, np.array([0.7, 100.0]), axis)
        np.testing.assert_allclose(guess, [0, 7], atol=1e-14)
        self.assertIsNone(Mixer()(x, x, trial, x, axis))
        self.assertIsNone(Mixer()(x, x, trial, np.array([0.999999, 7.0]), axis))
