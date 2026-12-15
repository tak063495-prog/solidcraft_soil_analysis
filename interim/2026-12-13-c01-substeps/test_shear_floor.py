"""Protect the predeclared controls and the frozen 10-case comparison."""

import copy
import unittest

from loading_view import render
from shear_floor_audit import LEVELS, OUT, read, validate
from shear_floor_controls import FLOORS, configuration, lower
from shear_floor_view import PAGE, catalog, prior


class ShearFloor(unittest.TestCase):
    def test_only_initial_shear_changes(self):
        self.assertEqual(FLOORS, {"default": 8, "balanced": 12})
        for n in LEVELS:
            for mode in FLOORS:
                data = configuration(n, mode)
                shear = data["settings"]["boundary_refinements"]["shear"]
                self.assertEqual(
                    shear.get("minimum_contact_substeps"),
                    None if mode == "default" else 3 * n // 64,
                )
                shear["minimum_contact_substeps"] = n // 16
                self.assertEqual(data, lower(n, "lower"))
        for n, m in ((256, "other"), (2048, "balanced")):
            with self.assertRaisesRegex(ValueError, "unplanned"):
                configuration(n, m)

    def test_full_triplets(self):
        data = read(OUT)
        validate(data)
        for mode, case in data["cases"].items():
            trial = case["trial"]
            self.assertEqual(trial["meets_on_prefix"], 22)
            self.assertEqual(trial["verdict"]["passed"], 154)
            self.assertEqual(
                sum(x["attempts"] for x in trial["levels"].values()),
                17461 if mode == "default" else 17455,
            )
            for k, v in case["shared"].items():
                self.assertEqual(v["first_difference"], {"stage": "shear", "sample": 1})
                self.assertFalse(any(v["category_mismatches"].values()))
                self.assertEqual(case["limits"][k]["first_changed_interval"], 168)
                self.assertEqual(case["limits"][k]["largest_subsequent_width"], 0.5)
            gate = case["gate"]
            self.assertFalse(gate["candidate"])
            self.assertEqual(gate["smaller"], 5)
            gaps = gate["comparison"]
            self.assertEqual(
                {
                    (key, stage, p)
                    for key, stages in gaps.items()
                    for stage, pairs in stages.items()
                    for p in ("coarse", "fine")
                    if not pairs[p]["smaller"]
                },
                {
                    ("reaction", "recontact", "coarse"),
                    ("reaction", "common", "coarse"),
                    ("plastic_dissipation", "recontact", "coarse"),
                },
            )
            for comparison in case["work"].values():
                self.assertLess(comparison["coarse"]["common"]["total"], 0)

    def test_tampering(self):
        raw = read(OUT)
        for mutate, msg in (
            (lambda c: c["shared"].pop("512"), "missing levels"),
            (lambda c: c["shared"]["256"].update(accepted=0), "geostatic prefix"),
            (
                lambda c: c["trial"]["levels"]["256"]["receipt"].update(
                    {"input.json": "bad"}
                ),
                "shear input",
            ),
            (lambda c: c["gate"].update(smaller=8), "original gate"),
            (
                lambda c: c["limits"]["256"].update(first_changed_interval=1),
                "shear widths",
            ),
            (lambda c: c["reaction"]["fine"]["nodes"].pop(), "reaction contributions"),
            (
                lambda c: c["work"]["lower"]["coarse"]["common"].update(total=0),
                "observed sum",
            ),
        ):
            data = copy.deepcopy(raw)
            mutate(data["cases"]["balanced"])
            with self.assertRaisesRegex(ValueError, msg):
                validate(data)

    def test_previous_ten_unchanged(self):
        result = catalog()
        previous = prior()
        self.assertEqual(
            list(result["cases"]), [*previous["cases"], "shear8", "shear12"]
        )
        for k in ("cases", "notes"):
            for name, row in previous[k].items():
                self.assertEqual(result[k][name], row)
        self.assertEqual(PAGE.read_bytes(), render(result))
