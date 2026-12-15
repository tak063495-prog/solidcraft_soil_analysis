import unittest
from fractions import Fraction

from shear_floor_reactions import OUT, PAIRS, PIN, SOURCE, STAGES, read, sha


class ShearReactionTest(unittest.TestCase):
    def test_both_references_and_components_close(self):
        data = read(OUT)
        self.assertEqual(data["archive"], PIN)
        self.assertEqual(sha(SOURCE), PIN)
        self.assertEqual(list(data["cases"]), ["default", "balanced"])
        for case in data["cases"].values():
            self.assertEqual(list(case), ["baseline", "lower"])
            for rows in case.values():
                self.assertEqual(list(rows), list(PAIRS))
                for row in rows.values():
                    self.assertEqual(list(row["stages"]), list(STAGES))
                    self.assertEqual(
                        [r[:2] for r in row["shear"].values()],
                        [[1, 167], [168, 188], [189, 256]],
                    )
                    values = row["stages"]
                    k, total = row["common"]
                    self.assertEqual(
                        sum(Fraction(sum(v), 2**p) for p, *v in values.values()),
                        Fraction(total, 2**k),
                    )
                    self.assertEqual(
                        [sum(r[j] for r in row["shear"].values()) for j in range(2, 5)],
                        values["shear"][1:],
                    )

    def test_main_contribution_is_after_transition(self):
        for name, case in read(OUT)["cases"].items():
            row = case["baseline"]["coarse"]
            p, total = row["common"]
            self.assertGreater(total, 0)
            scale = Fraction(2**p, total * 2 ** row["stages"]["shear"][0])
            values = row["shear"]["sliding"][2:]
            self.assertGreater(scale * values[2], Fraction(7, 10))
            self.assertAlmostEqual(
                float(sum(values) * scale),
                0.992499 if name == "default" else 1.027011,
                places=6,
            )
