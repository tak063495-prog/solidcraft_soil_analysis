import unittest

from contact_record import FLOORS, LEVELS


class ContactControls(unittest.TestCase):
    def test_direction_change_due_to_prior_dissipation(self):
        import numpy as np
        from return_work import split

        # Both differences in return-only work have the same sign, even
        # though the total cumulative-field gaps have opposite directions.
        result = split(np.array([[[0.0], [1.0]], [[2.0], [4.0]], [[0.0], [3.0]]]))
        self.assertEqual(result["carried"], -4)
        self.assertEqual(result["cross"], 0)
        self.assertEqual(result["return_only"], 1)
        self.assertEqual(result["total"], -3)
        self.assertEqual(result["cosine"], -1)

    def test_no_difference_has_no_direction(self):
        import numpy as np
        from return_work import split

        self.assertIsNone(split(np.zeros((3, 3, 2)))["cosine"])

    def test_only_recontact_changed_in_refinements(self):
        from contact import configuration

        key = "minimum_contact_substeps"
        for n in LEVELS:
            base = configuration(n, "graded")
            for value in (16, 17, 18, 20):
                mode = f"graded{value}"
                refined = configuration(n, mode)
                rule = refined["settings"]["boundary_refinements"]["recontact"]
                self.assertEqual(rule[key], n * value // 256)
                self.assertTrue(rule["cap_closed_increment"])
                self.assertTrue(rule["weight_closed_slip"])
                rule[key] = n * 15 // 256
                self.assertEqual(base, refined)

    def test_controls_scale_together(self):
        from contact import configuration

        key = "minimum_contact_substeps"
        for n in LEVELS:
            for mode, floors in FLOORS.items():
                data = configuration(n, mode)
                rules = data["settings"]["boundary_refinements"]
                nominal = data["joint_system"]["global_step_control"]["path_error"][key]
                self.assertEqual(
                    tuple(
                        rules[name].get(key, nominal)
                        for name in ("open", "recontact", "reverse", "return")
                    ),
                    tuple(k * n // 256 for k in floors),
                )
                self.assertEqual(rules["shear"][key], n // 16)
                self.assertEqual(rules["reload"][key], n // 16)
                self.assertTrue(rules["shear"]["cap_sliding_increment"])
