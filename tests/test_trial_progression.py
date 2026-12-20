import unittest

from scripts import trial_sectors as sectors
from scripts import trial_validation as v


class Progression(unittest.TestCase):
    def setUp(self):
        self.data = v.evidence("spatial.json")
        self.slip = v.evidence("slip.json")
        self.selected = sectors.local_map(v.evidence("sectors.json"), self.slip)[
            "selected"
        ]

    def check(self):
        return sectors.progression(
            self.data, self.slip, self.selected, v.FILES["fixed-868.json"]
        )

    def test_source_and_steps(self):
        self.data["5"]["source"]["chain"] = v.FILES["fixed-875.json"]
        with self.assertRaises(ValueError):
            self.check()
        self.data["5"]["source"]["chain"] = v.FILES["fixed-868.json"]
        self.data["5"]["rows"][12]["step"] = 865
        with self.assertRaises(ValueError):
            self.check()

    def test_spatial_and_directional_totals(self):
        row = self.data["p8"]["rows"][12]
        row["outside"][0] += 1
        with self.assertRaises(ValueError):
            self.check()
        row["outside"][0] -= 1
        row["transverse"][1] -= 1
        with self.assertRaises(ValueError):
            self.check()

    def test_only_display_outward_intervals(self):
        rows = self.check()
        p = rows["p8"][12]
        self.assertEqual(p["sliding_area"], (1000304, 1043667))
        self.assertEqual(p["tangent_input"], (1092934, 1129459))
        self.assertEqual(p["normal_input"], (6056, 26233))
        self.assertLess(p["transverse"][1], 4200)
        self.assertEqual(
            [x["step"] for x in rows["p8"] if x["total"][0] > 10**6], [852, 864]
        )
        self.assertLess(rows["5"][12]["total"][1], 24000)
        self.assertLess(rows["p8"][11]["area"][1], p["area"][0])
        self.assertLess(rows["p8"][13]["area"][1], p["area"][0])

    def test_common_denominator(self):
        self.data["5"]["rows"][7]["squares"][2] += 1
        with self.assertRaises(ValueError):
            self.check()
