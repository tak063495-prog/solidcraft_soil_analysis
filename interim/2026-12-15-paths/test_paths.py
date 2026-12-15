"""Guard against endpoint-only slope checks and accidental C-01 path changes."""

import unittest

import numpy as np
from contact import LEVELS, configuration, setup
from slope import continuous, edges


class Paths(unittest.TestCase):
    def test_intermediate_floors_keep_the_shear_and_reload_controls(self):
        from recontact_bridge import configuration as control

        for n in LEVELS:
            actual = configuration(n, "balanced")
            original = control(n, "lower")
            rules = original["settings"]["boundary_refinements"]
            for stage, floor in [
                ("open", 12),
                ("recontact", 18),
                ("reverse", 12),
                ("return", 12),
            ]:
                rules.setdefault(stage, {})["minimum_contact_substeps"] = (
                    floor * n // 256
                )
            self.assertEqual(actual, original)

    def test_integral_and_bound_cover_unobserved_depths(self):
        target = np.array([[1.0, 0.0]])
        samples = np.repeat(target[None], 5, axis=0)
        self.assertEqual(continuous(samples, target)["integrated_relative_l2"], 0)
        # First slab has residual 4 t (1-t) / 8. The ordinary depths all agree.
        samples[1, 0, 1] = 0.125
        check = continuous(samples, target)
        self.assertFalse(check["within_limits"])
        self.assertAlmostEqual(check["integrated_relative_l2"] ** 2, 4 / 15 / 64)
        self.assertGreaterEqual(
            check["all_depths_peak_relative_to_reference_max_upper"], 0.125
        )
        samples[1, 0, 1] = 0.015625
        self.assertTrue(continuous(samples, target)["within_limits"])

    def test_edges_require_quadratic_midpoint(self):
        ids = np.arange(5).reshape(-1, 1)
        mesh = {
            "tetrahedra10": [
                [0, 2, 10, 11, 1, 12, 13, 14, 15, 16],
                [4, 2, 17, 18, 3, 19, 20, 21, 22, 23],
            ]
        }
        edges(mesh, ids)
        mesh["tetrahedra10"][0][4] = 9
        with self.assertRaises((AssertionError, ValueError)):
            edges(mesh, ids)

    def test_only_local_contact_floors_change(self):
        for n in LEVELS:
            for mode in ("opening", "boundary"):
                data = configuration(n, mode)
                old, _ = setup(n)
                default = old["joint_system"]["global_step_control"]["path_error"][
                    "minimum_contact_substeps"
                ]
                rules = old["settings"]["boundary_refinements"]
                names = (
                    ["open"]
                    if mode == "opening"
                    else ["shear", "open", "recontact", "reverse", "reload", "return"]
                )
                for name in names:
                    spec = rules.setdefault(name, {})
                    key = "minimum_contact_substeps"
                    spec[key] = 2 * spec.get(key, default)
                self.assertEqual(data, old)


if __name__ == "__main__":
    unittest.main()
