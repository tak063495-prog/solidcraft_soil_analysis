"""Full-load paths must be independently verified before comparing displacements."""

import unittest

from scripts import trial_validation as v


class PathTests(unittest.TestCase):
    def setUp(self):
        self.data = v.evidence("paths.json")
        self.paths = self.data["paths"]

    def check(self):
        return v.refinement_checks(
            self.data, v.evidence("studies.json"), v.evidence("boundary.json")
        )

    def test_force_and_shared_prefix(self):
        self.check()
        self.assertAlmostEqual(self.data["final"]["max_mm"], 0.05381459002136195)
        self.assertEqual(self.data["final"]["peak_point"], 267)
        self.paths["joint62"]["history"][61][1] += 1e-3
        with self.assertRaises(ValueError):
            self.check()

    def test_full_load_requires_actual_equilibrium(self):
        self.paths["guards62"]["history"][-1][2] = 1e-9
        with self.assertRaises(ValueError):
            self.check()

    def test_reject_incomplete_second_path(self):
        path = self.paths["joint62"]
        path["history"][-1][0] = path["rust"]["progress"] = 0.99999
        with self.assertRaises(ValueError):
            self.check()

    def test_midpoint_must_be_present(self):
        self.paths["halfGuard"]["history"][0][0] -= 1e-5
        with self.assertRaises(ValueError):
            self.check()

    def test_no_extrapolation(self):
        self.data["comparison"]["half1345"] = self.data["final"]
        with self.assertRaises(ValueError):
            self.check()
        self.data["comparison"]["half1345"] = None
        self.data["shared"]["halfJoint"]["rows"][-1]["load"] += 1e-12
        with self.assertRaises(ValueError):
            self.check()
