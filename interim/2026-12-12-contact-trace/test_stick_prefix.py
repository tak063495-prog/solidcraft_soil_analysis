import unittest

import numpy as np
from stick_prefix import HERE, cone, load


class ConeTests(unittest.TestCase):
    def test_radius_and_strict_violation(self):
        p = np.zeros((2, 3, 15), object)
        p[:, 0] = 3
        p[:, 2] = 2
        self.assertEqual(cone(p), ("inside", 0))
        p[0, 1, 0] = 1
        self.assertEqual(cone(p), ("outside", 0))
        p[:, 0:2] = 0
        p[:, 2] = -2
        self.assertEqual(cone(p), ("outside", 0))

    def test_uncertain_coefficient_is_not_a_witness(self):
        p = np.zeros((2, 3, 15), object)
        p[:, 2] = 2
        p[1, 0, 6] = 4
        self.assertEqual(cone(p, 0), ("undecided", 0))
        self.assertEqual(cone(p)[0], "inside")
        with self.assertRaises(ValueError):
            cone(p.astype(float))

    def test_archive(self):
        data = load(HERE / "contact-travel" / "stick-prefix.json")
        for side in ("plus", "minus"):
            for key in ("p8", "4", "5", "6"):
                item = data[side][key]
                self.assertEqual(item["proved_zero"], 829)
                self.assertEqual(item["first_other"]["step"], 830)
                self.assertEqual(item["first_other"]["status"], "outside")
                self.assertIsNone(item["relative"])
