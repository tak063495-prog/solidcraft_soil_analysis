"""Independent reconstruction of the failed GMRES candidate, never an acceptance."""

import gzip
import unittest

import numpy as np
from compare import load
from experiment import HERE
from scipy.sparse import csr_matrix
from third_path_audit import check_vector, checked_log

BASE = HERE / "third-evidence"


class PathTest(unittest.TestCase):
    def setUp(self):
        self.expected = load(BASE / "summary.json")
        self.trace = gzip.decompress((BASE / "samples.csv.gz").read_bytes())
        self.ratios = (BASE / "ratios.csv").read_bytes()
        self.final = self.expected["final"]

    def run_check(self):
        return checked_log(
            self.trace, self.ratios, f"limit 3000 {self.final}", self.final
        )

    def test_log(self):
        info, rows = self.run_check()
        self.assertFalse(info["complete"])
        self.assertEqual(info["min"], self.expected["min"])
        self.assertEqual(
            rows,
            [
                (r["iteration"], r["measured"], r["compensated"])
                for r in self.expected["snapshots"]
            ],
        )

    def test_mismatched_sample(self):
        self.ratios = self.ratios.replace(b"1501,", b"1502,")
        with self.assertRaises(ValueError):
            self.run_check()

    def test_truncated(self):
        self.ratios = self.ratios[:-1]
        with self.assertRaises(ValueError):
            self.run_check()

    def test_nonfinite(self):
        self.ratios = self.ratios.rsplit(b",", 1)[0] + b",nan\n"
        with self.assertRaises(ValueError):
            self.run_check()

    def test_check_both_norms(self):
        x = np.ones(3)
        a = csr_matrix([[2.0**70, 1.0, -(2.0**70)], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        ratio = 1 / np.sqrt(3.0)
        self.assertTrue(check_vector(a, x, x, ratio, 0.0)["within_1e-10"])
        with self.assertRaisesRegex(ValueError, "integer interval"):
            check_vector(a, x, x, ratio, 1e-18)
        with self.assertRaisesRegex(ValueError, "ordinary"):
            check_vector(a, x, x, 0.0, 0.0)
