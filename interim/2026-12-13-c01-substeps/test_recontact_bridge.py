"""Keep three levels, exact inputs, complete histories and the strict 0.75 gate."""

import copy
import unittest

from bridge_view import PAGE, catalog, expanded, render
from recontact_bridge import FLOORS, configuration, original
from recontact_bridge_audit import LEVELS, OUT, read, validate


class RecontactBridge(unittest.TestCase):
    def test_only_one_floor_changes(self):
        self.assertEqual(FLOORS, {"lower": 12, "middle": 14})
        for n in LEVELS:
            source = original(n, "restored")
            for mode, count in FLOORS.items():
                data = configuration(n, mode)
                rules = data["settings"]["boundary_refinements"]["recontact"]
                self.assertEqual(rules["minimum_contact_substeps"], count * n // 256)
                rules["minimum_contact_substeps"] = n // 16
                self.assertEqual(data, source)
        for n, mode in ((32, "middle"), (512, "other")):
            with self.assertRaisesRegex(ValueError, "unplanned"):
                configuration(n, mode)

    def test_archive_and_prefix(self):
        data = read(OUT)
        validate(data)
        for case in data["cases"].values():
            for pair in case["shared"].values():
                self.assertEqual(pair["common_prefix"], 768)
                self.assertEqual(pair["first_difference"]["stage"], "recontact")
            trial = case["trial"]
            gate = case["gate"]
            self.assertEqual(
                gate["candidate"], trial["passed"] and gate["smaller"] == 8
            )
            self.assertEqual(trial["meets_on_prefix"], 22)
            self.assertEqual(trial["verdict"]["passed"], 154)
            self.assertFalse(gate["candidate"])
            self.assertEqual(gate["smaller"], 6)
            self.assertEqual(
                [
                    (metric, scope, pair)
                    for metric, scopes in gate["comparison"].items()
                    for scope, pairs in scopes.items()
                    for pair in ("coarse", "fine")
                    if not pairs[pair]["smaller"]
                ],
                [
                    ("reaction", "recontact", "coarse"),
                    ("plastic_dissipation", "common", "coarse"),
                ],
            )
        for mode, expected in (("lower", 0.0009674), ("middle", 0.2225586)):
            entry = data["cases"][mode]["gate"]["comparison"]["plastic_dissipation"][
                "common"
            ]["coarse"]
            self.assertAlmostEqual(entry["change"], expected, delta=5.1e-8)

    def test_tampering(self):
        raw = read(OUT)
        for change, error in (
            (lambda c: c["trial"]["levels"].pop("1024"), "missing level"),
            (lambda c: c["shared"]["256"].update(common_prefix=767), "opening prefix"),
            (
                lambda c: c["trial"]["levels"]["512"]["receipt"].update(
                    {"input.json": "bad"}
                ),
                "case input",
            ),
            (lambda c: c["gate"].update(smaller=9), "strict comparison"),
            (
                lambda c: c["work"]["baseline"]["coarse"]["observed"].update(
                    returned=0
                ),
                "observed sum",
            ),
            (
                lambda c: c["work"]["restored"]["fine"]["sources"]["reverse"][
                    "return"
                ].__setitem__(1, 1),
                "stage work",
            ),
            (lambda c: c["widths_times_N"]["256"]["return"].pop(), "width counts"),
        ):
            data = copy.deepcopy(raw)
            change(data["cases"]["lower"])
            with self.assertRaisesRegex(ValueError, error):
                validate(data)

    def test_retain_eight_previous_cases_and_their_notes(self):
        old = expanded()
        data = catalog()
        self.assertEqual(PAGE.read_bytes(), render(data))
        self.assertEqual(list(data["cases"]), [*old["cases"], "bridge12", "bridge14"])
        for name, record in old["cases"].items():
            self.assertEqual(data["cases"][name], record)
        for k, v in old["notes"].items():
            self.assertEqual(data["notes"][k], v)
        self.assertEqual(old, expanded())
