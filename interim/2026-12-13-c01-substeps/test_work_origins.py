import csv
import math
import unittest

import numpy as np
from work_origins import HERE, PAIRS, SOURCES, allocate, integrate, read


class WorkOrigins(unittest.TestCase):
    def test_later_observation_can_be_due_to_first_increment(self):
        values = np.zeros((2, 2, 4, 1), dtype=object)
        values[0, 0, :, 0] = [0, 1, 2, 3]
        values[1, 0, :, 0] = [0, 2, 3, 4]
        data, terms = allocate(values, 1)
        self.assertEqual(data["largest_origin"], 1)
        self.assertEqual(data["largest_observation"], 3)
        self.assertEqual(data["largest_point"], 0)
        self.assertEqual(data["level_terms"], [15, 0])
        self.assertEqual(terms, [[15, 0, 15, 3], [0, 0, 0, 5], [0, 0, 0, 7]])
        same, flat = allocate(values[[0, 0]], 1)
        self.assertIsNone(same["largest_origin"])
        self.assertIsNone(same["largest_point"])
        self.assertFalse(np.any(flat))

    def test_finer_sign_and_arbitrary_precision(self):
        values = np.zeros((2, 2, 3, 1), dtype=object)
        values[:, 0, :, 0] = [2, 5, 7]
        values[0, 1, :, 0] = [1, 3, 4]
        values[1, 1, :, 0] = [1, 3, 5]
        data, terms = allocate(values * (1 << 140), 1 << 140)
        self.assertEqual(data["level_terms"], [0, -5])
        self.assertEqual(data["numerators"]["total"], str(-5 << 280))
        self.assertEqual(terms[-1], [0, -5, -5, -5])

    def test_area_integration_precedes_squaring(self):
        values = np.zeros((2, 2, 2, 2), dtype=object)
        values[1, 0, 1] = [3, 0]
        values[1, 1, 1] = [0, 1]
        energy, denominator = integrate(values, 2, np.array([0.25, 0.75]))
        self.assertEqual(energy[1, 0, 1, 0] / denominator, 375)
        self.assertEqual(allocate(energy, denominator)[0]["after"], 0)
        self.assertGreater(allocate(values, 2)[0]["after"], 0)
        with self.assertRaisesRegex(ValueError, "quadrature"):
            integrate(values, 2, np.array([1.0, 0.0]))

    def test_reject_invalid_prefix_and_decreasing_work(self):
        values = np.zeros((2, 2, 3, 1), dtype=object)
        values[0, 0, 0, 0] = 1
        with self.assertRaisesRegex(ValueError, "initial"):
            allocate(values, 1)
        values[1, 0, 0, 0] = 1
        with self.assertRaisesRegex(ValueError, "decreasing"):
            allocate(values, 1)

    def test_archived_origins_energy_and_field_scores(self):
        raw = read(HERE / "work-origins.json")
        data = raw["routes"]
        with (HERE / "work-origins.csv").open(encoding="utf8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 156)
        self.assertEqual(data["original"]["result"], data["alternate"]["result"])
        for route, digest in SOURCES.items():
            self.assertEqual(data[route]["weighted"], digest)
            result = data[route]["result"]
            for pair in PAIRS:
                entries = [r for r in rows if r["route"] == route and r["pair"] == pair]
                self.assertEqual(
                    [int(r["grid_end"]) for r in entries],
                    list(range(result["full_grid"], 257)),
                )
                for field, unit in (
                    ("density", "kpa_m_squared"),
                    ("integral", "j_squared"),
                ):
                    detail = result["pairs"][pair][field]
                    total = detail["squared_change"]
                    numerators = detail["numerators"]
                    self.assertEqual(
                        int(numerators["total"]), sum(map(int, numerators["levels"]))
                    )
                    for name in ("sum_origin", "observed"):
                        self.assertTrue(
                            math.isclose(
                                math.fsum(float(r[f"{name}_{unit}"]) for r in entries),
                                total,
                                rel_tol=1e-14,
                            )
                        )
                if pair == "fine":
                    field = result["pairs"][pair]["density"]
                    self.assertTrue(
                        0.002 < field["after"] / field["before"] - 1 < 0.0021
                    )
                    self.assertEqual(field["largest_point"], 11)
                    self.assertGreater(
                        sum(float(r["sum_origin_kpa_m_squared"]) for r in entries[:4])
                        / field["squared_change"],
                        0.9999,
                    )
                    self.assertGreater(field["level_terms"][0], 0)


if __name__ == "__main__":
    unittest.main()
