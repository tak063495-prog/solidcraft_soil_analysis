"""Guard the 48 derivative decisions and all 1,728 terminal coefficients."""

import csv
import io
import math
import unittest

from tangent_view import AXES, HEADER, METHODS, PAGE, catalog, render, spreadsheet


class TangentView(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = catalog()

    def test_independent_measurements(self):
        self.assertEqual(PAGE.read_bytes(), render(self.data))
        self.assertEqual(len(self.data["rows"]), 48)
        counts = dict.fromkeys(METHODS, 0)
        for r in self.data["rows"]:
            pairs = list(zip(r["analytic"], r["estimate"], strict=True))
            error = [abs(a - d) / (1 + abs(d)) for a, d in pairs]
            norm = math.sqrt(
                math.fsum((a - d) ** 2 for a, d in pairs)
                / math.fsum(d * d for _, d in pairs)
            )
            self.assertEqual(r["errors"], error)
            self.assertEqual(r["max"], max(error))
            self.assertTrue(math.isclose(r["norm"], norm, rel_tol=1e-14))
            self.assertEqual(r["passed"], max(error) < 1e-6 and norm < 2e-8)
            counts[r["method"]] += int(r["passed"])
        self.assertEqual(list(counts.values()), [0, 0, 8, 8, 6, 8])
        with self.assertRaisesRegex(ValueError, "unsafe"):
            render({"title": "</script>"})

    def test_csv_keeps_column_major_order(self):
        reader = csv.DictReader(io.StringIO(spreadsheet(self.data).decode("ascii")))
        self.assertEqual(reader.fieldnames, HEADER)
        records = list(reader)
        self.assertEqual(len(records), 1728)
        for i, row in enumerate(records):
            r = self.data["rows"][i // 36]
            self.assertEqual(
                (row["strain"], row["stress"]), (AXES[i % 36 // 6], AXES[i % 6])
            )
            self.assertEqual(int(row["passed"]), int(r["passed"]))
            self.assertEqual(float(row["analytic"]), r["analytic"][i % 36])
            self.assertEqual(float(row["difference_estimate"]), r["estimate"][i % 36])
            self.assertEqual(float(row["scaled_component_error"]), r["errors"][i % 36])
