import unittest

from scripts import trial_sectors as sectors
from scripts import trial_validation as validation


class Sectors(unittest.TestCase):
    def setUp(self):
        self.data = validation.evidence("sectors.json")
        self.archive = validation.evidence("slip.json")

    def test_group_is_sufficient_even_without_other_cells(self):
        record = sectors.local_map(self.data, self.archive)
        self.assertEqual(record["share_ppm"], 940659)
        self.assertEqual(record["lower_ppb"], 1000904)
        self.assertEqual(len(record["selected"]), 251)
        self.assertEqual(record["5"]["range"], (0, 22428))
        subset = record["selected"]
        m = self.data["p8"]

        def lower(idx):
            return sum(m["cells"][j][0] for j in idx) * 10**6

        self.assertGreater(lower(subset), m["squares"][3])
        self.assertLessEqual(lower(subset[:-1]), m["squares"][3])

    def test_cell_and_total_must_agree(self):
        self.data["p8"]["cells"][0][1] += 1
        with self.assertRaises(ValueError):
            sectors.local_map(self.data, self.archive)

    def test_cannot_swap_histories(self):
        self.data["5"]["source"]["stored"] = self.data["p8"]["source"]["stored"]
        with self.assertRaises(ValueError):
            sectors.local_map(self.data, self.archive)
