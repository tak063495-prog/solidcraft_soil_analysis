import copy
import gzip
import unittest

import numpy as np
from compare import load
from experiment import HERE
from force_gravity import PARENT, TARGET
from force_zero import interpolate
from force_zero_audit import validate
from test_force_amplitude import read_log


class WholeTrialTests(unittest.TestCase):
    def test_interpolate(self):
        a = np.array([1.0])
        b = np.array([5.0])
        x, t = interpolate((a, 1), (b, -3))
        self.assertEqual(t, 0.25)
        np.testing.assert_array_equal(x, [2.0])
        with self.assertRaises(ValueError):
            interpolate((a, 1), (b, 3))

    def test_one_full_increment(self):
        folder = HERE / "native-whole"
        direct, root, log = [
            read_log(folder, key) for key in ("direct", "root", "replay")
        ]
        a, b = [
            [
                gzip.decompress((folder / f"{tag}-{i}.bin.gz").read_bytes())
                for i in range(n)
            ]
            for tag, n in (("direct", 3), ("root", 4))
        ]
        report = validate(direct, root, log, a, b)
        self.assertEqual(report, load(folder / "summary.json"))
        self.assertFalse(report["original_job_advanced"])
        self.assertEqual(TARGET - PARENT, 1 / 4096)
        self.assertLess(report["native_trial"]["force"], 1e-8)
        self.assertLess(report["native_trial"]["strain"], 0.05)
        for i, key, value in (
            (-3, "from", TARGET),
            (-3, "strain", 0.051),
            (-4, "newton_iteration", 1),
            (-1, "accepted", True),
            (-3, "gravity", 1.0),
        ):
            bad = copy.deepcopy(log)
            bad[i][key] = value
            with self.assertRaises(ValueError):
                validate(direct, root, bad, a, b)
        with self.assertRaises(ValueError):
            validate(direct, root, log, a, b[:-1] + [b[0]])
