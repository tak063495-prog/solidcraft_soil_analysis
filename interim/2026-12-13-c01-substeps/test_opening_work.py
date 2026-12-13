import math
import unittest

import numpy as np
from opening_work import (
    FLOOR,
    GRID,
    HERE,
    KEYS,
    PAIRED,
    decomposition,
    frozen_start,
    read,
    sha,
)
from paired_floor import LEVELS, paired, with_shear
from recontact_floor import same_prefix


class WorkCancellation(unittest.TestCase):
    def test_exact_cross_terms_and_small_roundoff_are_retained(self):
        data = np.zeros((4, 3, GRID, 32))
        data[1, 1:, 0:, 0] = 4
        data[2, 0, :, 0] = 3
        data[3] = data[1] + data[2]
        data[3, 2, :, 0] = math.nextafter(4, math.inf)
        r = decomposition(data, 0)
        g = r["coarse"]["gram_numerators"]
        self.assertEqual(int(g[1][2]), -12 * int(r["coarse"]["total_numerator"]))
        self.assertEqual(r["coarse"]["plastic_numerical_cosine"], -1)
        self.assertEqual(r["maximum_absolute_residual"], math.ulp(4))
        self.assertGreater(int(r["fine"]["total_numerator"]), 0)
        self.assertEqual(
            r["fine"]["total_numerator"], r["fine"]["gram_numerators"][3][3]
        )

    def test_tail_cannot_hide_reclosure_or_work_changes(self):
        status = np.ones((3, GRID, 32))
        channels = np.zeros((4, 3, GRID, 32))
        status[:, 13:] = 0
        self.assertEqual(frozen_start(status, channels), 13)
        channels[3, 1, 60, 0] = 1
        with self.assertRaisesRegex(ValueError, "work changes"):
            frozen_start(status, channels)
        status[1, -1, 0] = 2
        with self.assertRaisesRegex(ValueError, "persistent"):
            frozen_start(status, channels)

    def test_paired_input_preserves_previous_stage_and_all_acceptance_checks(self):
        data = read(PAIRED)
        self.assertEqual(data["baseline_sha256"], sha(FLOOR))
        self.assertEqual(data["driver_sha256"], read(FLOOR)["driver_sha256"])
        self.assertEqual(data["verdict"]["exceptions"], {"endpoint_work": ["open"]})
        self.assertEqual(data["verdict"]["passed"], 153)
        self.assertEqual(data["meets_on_prefix"], 22)
        for n in LEVELS:
            base = paired(n)
            probe = with_shear(n)
            self.assertEqual(
                probe["settings"]["boundary_refinements"].pop("shear"),
                {"minimum_contact_substeps": n // 16},
            )
            self.assertEqual(probe, base)
            same_prefix(data["comparisons"][str(n)], "open")
            for stage in data["levels"][str(n)]["stages"]:
                self.assertLessEqual(stage["attempts"], 1787)
                self.assertLessEqual(stage["max_force"], 1e-10)
                self.assertLessEqual(stage["max_slip_ratio"], 1)
                self.assertLessEqual(stage["max_work_ratio"], 1)

    def test_archived_matrix_and_tail_reconstruct_every_original_norm(self):
        results = read(HERE / "opening-work.json")
        for label, source in [("before", FLOOR), ("after", PAIRED)]:
            study = read(source)
            r = results[label]
            self.assertEqual(r["source_sha256"], sha(source))
            self.assertEqual(r["full_open_sample"], 14)
            self.assertEqual(r["fully_open_count"], 243)
            self.assertLess(r["maximum_absolute_residual"], 7e-16)
            for key in KEYS:
                self.assertEqual(
                    {"points": GRID, **r["metrics"][key]["stage"]},
                    study["fields"][key]["by_stage"]["open"],
                )
            for name in ("coarse", "fine"):
                a = r[name]
                exact = int(a["total_numerator"])
                gram = [[int(x) for x in row] for row in a["gram_numerators"]]
                self.assertEqual(gram, [list(v) for v in zip(*gram, strict=True)])
                self.assertEqual(exact, sum(map(sum, gram)))
                self.assertEqual(
                    exact,
                    int(a["before_fully_open_numerator"])
                    + 243 * int(a["single_fully_open_numerator"]),
                )
                self.assertLess(a["plastic_numerical_cosine"], -0.99)
                self.assertTrue(
                    math.isclose(
                        math.sqrt(exact / (1 << r["denominator_power_of_two"])),
                        r["metrics"]["endpoint_work"]["stage"][name + "_norm"],
                        rel_tol=1e-12,
                    )
                )
        recovered = results["subsequent_dissipation"]
        self.assertEqual(recovered["source_sha256"], sha(PAIRED))
        self.assertLess(recovered["recontact_endpoint"]["cosine"], 0)
        for row in recovered["stages"].values():
            self.assertTrue(row["cumulative"]["meets"])
