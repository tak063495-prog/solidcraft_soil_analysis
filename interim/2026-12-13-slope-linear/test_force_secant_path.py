import copy
import gzip
import unittest

import numpy as np
from compare import load
from experiment import HERE
from force_gravity import PARENT
from force_secant_audit import inspect
from force_secant_path import predict
from test_force_amplitude import read_log


class SecantTests(unittest.TestCase):
    def test_accepted_history(self):
        for fine in (False, True):
            folder = HERE / ("native-secant-fine" if fine else "native-secant")
            log = read_log(folder, "trace")
            replay = read_log(folder, "replay")
            data = load(folder / "summary.json")
            points = {
                r["index"]: gzip.decompress(
                    (folder / f"point-{r['index']}.bin.gz").read_bytes()
                )
                for r in data["trials"]
            }
            self.assertEqual(inspect(log, points, fine), data)
            passed = [r["divisor"] for r in data["trials"] if r["passed"]]
            self.assertEqual(passed, [32, 24, 16, 8, 4] if fine else [80, 64, 48])
            self.assertEqual(replay[-1]["progress"], PARENT)
            self.assertFalse(replay[-1]["accepted"])
            trial = [r for r in replay if r.get("mode") == 5][-1]
            self.assertEqual(trial["gravity"], data["temporary_end"])
            self.assertLessEqual(trial["force"], 1e-8)
            bad = copy.deepcopy(log)
            next(r for r in bad if r["kind"] == "result")["passed"] = False
            with self.assertRaises(ValueError):
                inspect(bad, points, fine)

    def test_direction(self):
        p = np.array([1.0, 0.0])
        x = p * 2
        np.testing.assert_array_equal(predict(p, x, 3, 1.0, p), 5 * p)
        for delta, factor, v in ((-1, 1.0, p), (1, 0.0, p), (1, 1.0, -p)):
            with self.assertRaises(ValueError):
                predict(p, x, delta, factor, v)
