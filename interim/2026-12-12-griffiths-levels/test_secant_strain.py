import unittest

import numpy as np
from secant_strain import maximum, partitions


class NewtonHistory(unittest.TestCase):
    def setUp(self):
        stage = "geostatic_equilibration"
        reason = "converged_material_force"
        self.trial = {
            "stage": stage,
            "accepted": True,
            "progress_from": 0.0,
            "progress_to": 0.25,
            "reason": reason,
            "relative_force_residual": 1e-10,
            "newton_iterations": 0,
        }
        base = {"stage_index": 0, "stage": stage, "progress": 0.25}
        self.events = [
            {**base, "kind": "attempt_started"},
            {
                **base,
                "kind": "newton",
                "newton_iteration": 0,
                "relative_force_residual": 1e-10,
                "maximum_material_partitions": 1,
            },
            {
                **base,
                "kind": "accepted",
                "newton_iteration": 0,
                "reason": reason,
                "relative_force_residual": 1e-10,
            },
        ]

    def test_zero_correction_at_retained_endpoint(self):
        stream = iter(self.events + [{"kind": "attempt_started"}])
        summary = partitions([self.trial], stream)
        self.assertEqual(
            summary["zero_corrections"],
            [{"attempt": 1, "end": 0.25, "maximum_partitions": 1}],
        )
        self.assertEqual(summary["last_maxima"], [1])
        self.assertEqual(next(stream), {"kind": "attempt_started"})

    def test_wrong_endpoint_or_invalid_partition_is_rejected(self):
        for i, key, value in (
            (0, "progress", 0.26),
            (1, "maximum_material_partitions", 0),
            (2, "relative_force_residual", 1e-9),
        ):
            events = [dict(e) for e in self.events]
            events[i][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                partitions([self.trial], events)


class StrainComponents(unittest.TestCase):
    def setUp(self):
        self.mesh = {
            "nodes": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
            "tetrahedra": [[0, 1, 2, 3]],
        }

    def test_engineering_shear_and_normal_components(self):
        delta = np.zeros((4, 3))
        delta[1, 0] = 0.125
        delta[1, 1] = -0.25
        delta[2, 0] = -0.125
        delta[3, 2] = -0.0625
        result = maximum(self.mesh, delta, 0.125)
        self.assertEqual(result["strain_l1"], 0.5625)
        self.assertEqual(result["required"], 5)
        self.assertEqual(result["over_one_substep"], 1)

    def test_rigid_motion_and_invalid_values(self):
        delta = np.ones((4, 3))
        delta[2, 0] += 1
        delta[1, 1] -= 1
        result = maximum(self.mesh, delta, 1e-5)
        self.assertEqual(result["strain_l1"], 0)
        self.assertEqual(result["required"], 1)
        with self.assertRaises(ValueError):
            maximum(self.mesh, delta, 0)
        delta[0, 0] = np.nan
        with self.assertRaises(ValueError):
            maximum(self.mesh, delta, 1e-5)


if __name__ == "__main__":
    unittest.main()
