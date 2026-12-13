import copy
import json
import math
import unittest
from unittest.mock import patch

from boundary_report import BASELINES, SOURCE, payload, reclosure_details
from fixed_reclosure import (
    CANDIDATE,
    CLOSING,
    FIXED,
    FLOOR,
    HERE,
    LEVELS,
    changed,
    check_reuse,
    common_choice,
    controls,
    fixed,
    read,
    refined,
    sha,
)
from mid_reclosure import MID, midpoint
from recontact_analysis import schedule
from validation_opening import MIDPOINT_SHA256, opening


class ReclosureStudy(unittest.TestCase):
    def test_change_record_is_stable_under_json_roundtrip(self):
        def row(a, b):
            return json.dumps(
                {
                    "stage": "recontact",
                    "from": a,
                    "to": b,
                    "accepted": True,
                    "rolled_back": False,
                }
            )

        result = schedule([row(0, 1)], [row(0, 0.25), row(0.25, 1)])
        self.assertEqual(result["first_changed_move"]["before"], [0, 1, True])
        self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)

    def test_only_one_fixed_column_preserves_other_controls(self):
        self.assertEqual(common_choice(), {256: "G", 512: "D", 1024: "C"})
        for n in LEVELS:
            expected = controls(n)["C"]
            candidate = fixed(n)
            count = (
                candidate["settings"]["boundary_refinements"]
                .pop("recontact", {})
                .get("minimum_contact_substeps", n // 32)
            )
            self.assertEqual(count, 32)
            self.assertEqual(candidate, expected)
            for make, floor in (
                (changed, n // 16),
                (refined, n // 8),
                (midpoint, 3 * n // 64),
            ):
                data = make(n)
                control = data["settings"]["boundary_refinements"].pop("recontact")
                self.assertEqual(control, {"minimum_contact_substeps": floor})
                self.assertEqual(data, expected)

    def test_changed_or_ambiguous_controls_refused(self):
        def wrong(n):
            data = controls(n)
            data["G"]["settings"]["boundary_refinements"]["recontact"][
                "minimum_contact_substeps"
            ] = n // 16
            return data

        def altered(n):
            data = controls(n)
            data["D"]["stages"][1]["target_factor"] = 1
            return data

        for fn in (wrong, altered):
            with (
                patch("fixed_reclosure.controls", side_effect=fn),
                self.assertRaises(ValueError),
            ):
                common_choice()

    def test_reused_fields_are_identical_and_anchored_to_d(self):
        data = read(FIXED)
        check_reuse(data)
        self.assertEqual(BASELINES[FIXED], FLOOR)
        self.assertEqual(BASELINES[CLOSING], FLOOR)
        self.assertEqual(BASELINES[MID], FLOOR)
        for n, src in zip(LEVELS, (CLOSING, FLOOR, CANDIDATE), strict=True):
            self.assertEqual(data["levels"][str(n)], read(src)["levels"][str(n)])
        for key in (
            "input_sha256",
            "dissipation_sha256",
            "trace_sha256",
            "result_sha256",
        ):
            changed_row = copy.deepcopy(data)
            changed_row["levels"]["256"][key] = "0" * 64
            with self.assertRaisesRegex(ValueError, "does not match"):
                check_reuse(changed_row)
        data["reused"]["512"] = "C"
        with self.assertRaisesRegex(ValueError, "common floor"):
            check_reuse(data)

    def test_force_phases_and_dissipation_matches_every_stage(self):
        study = read(HERE / "reclosure-paths.json")
        for key, src in (("G", CLOSING), ("H", FIXED), ("I", MID)):
            item = study[key]
            self.assertEqual(item["baseline_sha256"], sha(FLOOR))
            force = item["reaction"]
            self.assertEqual(
                force["first_changed_reaction_sample"],
                {"256": 231, "512": None if key == "H" else 231, "1024": 231},
            )
            for value in force["integer_numerators"].values():
                self.assertEqual(
                    sum(map(int, value["by_level"].values())),
                    int(value["after"]) - int(value["before"]),
                )
            closed = force["margin_millinewton_squared"]["closed"]["after"]
            self.assertGreater(closed if key == "I" else -closed, 0)
            diss = item["plastic_dissipation"]
            self.assertEqual(diss["source_sha256"], sha(src))
            self.assertTrue(diss["recontact_endpoint"]["meets"])
            results = read(src)["fields"]["plastic_dissipation"]["by_stage"]
            for stage, row in diss["stages"].items():
                self.assertEqual(results[stage], {"points": 256, **row["cumulative"]})
                matrix = row["matrix_numerators"]
                self.assertEqual(
                    sum(int(s) for line in matrix for s in line),
                    int(row["dot_numerator"]),
                )
            cosine = results["return"]["cosine"]
            self.assertGreater(cosine if key == "I" else -cosine, 0)
        self.assertIsNone(study["H"]["schedules"]["512"]["first_changed_move"])
        self.assertEqual(study["H"]["schedules"]["512"]["common_targets"], 638)

    def test_dashboard_refuses_a_changed_split_or_margin(self):
        rows = [read(p) for p in SOURCE]
        d = read(HERE / "recontact-analysis.json")
        trials = read(HERE / "reclosure-paths.json")
        values = payload()["phases"]
        self.assertEqual([r[0] for r in values], [2, 3, 6, 7, 8])
        self.assertEqual([r[-1] > 0 for r in values], [False, True, False, False, True])
        for _, a, b, c, v in values:
            self.assertTrue(math.isclose(a + b + c, v, rel_tol=1e-12))
        trials["G"]["reaction"]["integer_numerators"]["closing"]["after"] = "0"
        with self.assertRaisesRegex(ValueError, "phase contributions"):
            reclosure_details(rows, d, trials)
        d["split"]["first"] += 1
        with self.assertRaisesRegex(ValueError, "transition"):
            reclosure_details(rows, d, trials)

    def test_new_validation_changes_only_the_open_target(self):
        self.assertEqual(sha(MID), MIDPOINT_SHA256)
        for n in LEVELS:
            kept = HERE / "midpoint-cases" / f"n{n}.json"
            self.assertEqual(read(kept), midpoint(n))
            self.assertEqual(sha(kept), read(MID)["levels"][str(n)]["input_sha256"])
            case = opening(n)
            self.assertEqual(case["stages"][1]["target_factor"], 0.9)
            case["stages"][1]["target_factor"] = 0.8
            self.assertEqual(case, midpoint(n))

    def test_midpoint_volume_reconstruction(self):
        data = read(HERE / "volume-path-midpoint.json")
        self.assertEqual(data["source_sha256"], sha(MID))
        for key in ("from_total_displacement", "from_reported_strain"):
            entries = [
                stage[key] for r in data["levels"].values() for stage in r.values()
            ]
            self.assertEqual(sum(row["components"] for row in entries), 1741824)
            self.assertLessEqual(max(row["max_binary64_steps"] for row in entries), 1)
