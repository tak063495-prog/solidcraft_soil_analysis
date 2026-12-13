"""The archived switch tests keep the old parent and failed solve."""

import gzip
import json
import unittest
from pathlib import Path

from compare import load
from late_switch_audit import compare

BASE = Path(__file__).parent / "late-switch-evidence"


def log(name):
    return [
        json.loads(x)
        for x in gzip.decompress(
            (BASE / (name + ".jsonl.gz")).read_bytes()
        ).splitlines()
    ]


class TestSwitch(unittest.TestCase):
    def setUp(self):
        self.data = log("switch")
        self.original = log("original")
        self.settings = load(BASE / "settings.json")
        self.binary = load(BASE / "build.json")["binary"]

    def run_audit(self):
        return compare(self.data, self.original, self.settings, self.binary)

    def test_summary(self):
        self.assertEqual(self.run_audit(), load(BASE / "summary.json"))
        self.assertEqual(self.run_audit()["linear"], 10390)
        self.assertEqual(self.run_audit()["verdict"], "gmres")

    def test_modified_force(self):
        self.data[-3]["relative_force_residual"] *= 0.99
        with self.assertRaises(ValueError):
            self.run_audit()

    def test_changed_parent(self):
        self.data[0]["parent"] = "0" * 64
        with self.assertRaises(ValueError):
            self.run_audit()

    def test_budget(self):
        self.data[0]["settings"]["linear_solver"]["options"]["maximum_iterations"] = (
            3001
        )
        with self.assertRaises(ValueError):
            self.run_audit()

    def test_spurious_rollback(self):
        self.data[-1]["state"] = "1" * 64
        with self.assertRaises(ValueError):
            self.run_audit()

    def test_earlier_switch(self):
        self.data[0]["settings"]["linear_solver"]["options"]["ilut_after_restarts"] = 2
        with self.assertRaises(ValueError):
            self.run_audit()

    def test_unknown_exit(self):
        self.data[-1]["reason"] = "converged_material_force"
        with self.assertRaises(ValueError):
            self.run_audit()
