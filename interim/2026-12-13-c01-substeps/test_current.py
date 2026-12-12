import hashlib
import json
import unittest

import numpy as np
from assess import CATEGORIES, GRID, STAGES
from balance import enforce
from current_audit import change
from current_root import REVISION, UPDATES
from transfer import transfer_case
from uniform import CAP, HERE, LEVELS, ROUTES, path_case, read, sha


class Change(unittest.TestCase):
    def test_only_opening_changes(self):
        for n in LEVELS:
            case = transfer_case(n)
            self.assertEqual(case["stages"][1]["target_factor"], 0.8)
            case["stages"][1]["target_factor"] = 1.0
            self.assertEqual(case, path_case("original", n, refine_local=True))

    def test_unmodified(self):
        x = np.array([[1, 3], [0, 4]])
        self.assertEqual(
            change(x, x),
            {
                "changed_components": 0,
                "first_changed_grid_index": None,
                "peak_absolute_change": 0.0,
                "peak_grid_index": None,
            },
        )

    def test_first_and_peak(self):
        a = np.zeros((4, 2, 2))
        b = a.copy()
        b[1, 1, 1] = 0.4
        b[2, 0, 0] = -3
        self.assertEqual(
            change(a, b),
            {
                "changed_components": 2,
                "first_changed_grid_index": 1,
                "peak_absolute_change": 3.0,
                "peak_grid_index": 2,
            },
        )

    def test_classification(self):
        a = np.array([0, 2, 0], dtype=np.uint8)
        self.assertEqual(
            change(a, a + 1, True),
            {"changed_components": 3, "first_changed_grid_index": 0},
        )

    def test_invalid(self):
        for x in ([], [1, 2], [np.inf], [np.nan]):
            with self.assertRaises(ValueError):
                change(np.array([1]), np.array(x))


def saved_sha(value):
    return hashlib.sha256(
        (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()
    ).hexdigest()


class RetainedExperiments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prior = read(HERE / "root.json")
        cls.study = read(HERE / "current.json")
        cls.delta = read(HERE / "current-delta.json")
        cls.reduced = read(HERE / "transfer.json")

    def test_revisions_and_comparators(self):
        old = self.prior["build"]
        new = self.study["build"]
        self.assertEqual(new["revision"], REVISION)
        self.assertEqual(new["previous_sha256"], sha(HERE / "root.json"))
        self.assertEqual(new["proposal"], "same_side_closing")
        self.assertEqual(new["cap"], CAP)
        prior = read(HERE / "prior-compiled.json")
        self.assertEqual(len(prior), 99)
        self.assertEqual(prior.keys(), new["compiled"].keys())
        self.assertEqual({k for k in prior if prior[k] != new["compiled"][k]}, UPDATES)
        self.assertEqual({k: prior[k] for k in old["compiled"]}, old["compiled"])
        for key in ("compiled", "original"):
            self.assertTrue(old[key].keys() <= new[key].keys())
            self.assertEqual(
                {k for k, h in old[key].items() if new[key][k] != h}, UPDATES
            )
        self.assertEqual(self.delta["study_sha256"], sha(HERE / "current.json"))
        self.assertEqual(self.reduced["build_sha256"], saved_sha(new))
        self.assertEqual(self.reduced["driver_sha256"], new["driver_sha256"])
        self.assertEqual(self.reduced["opening_factor"], 0.8)
        for key in (
            "mesh_sha256",
            "ground_sha256",
            "independent_limits",
            "local_floor_by_level",
        ):
            self.assertEqual(self.prior[key], self.study[key])
            self.assertEqual(self.prior[key], self.reduced[key])

    def test_categorical_and_coordinate_changes(self):
        for route in ROUTES:
            for n, count in zip(LEVELS, [101, 90, 88], strict=True):
                earlier = self.prior["routes"][route]["levels"][str(n)]
                new = self.study["routes"][route]["levels"][str(n)]
                for key in ("source_sha256", "input_sha256", "accepted", "attempts"):
                    self.assertEqual(earlier[key], new[key])
                delta = self.delta["routes"][route][str(n)]
                self.assertTrue(delta["complete"])
                schedule = delta["schedule"]
                self.assertTrue(schedule["same_decisions"])
                fields = delta["fields"]
                self.assertEqual(len(fields), 22)
                self.assertEqual(
                    set(fields), set(self.study["routes"][route]["fields"])
                )
                self.assertTrue(
                    all(fields[k]["changed_components"] == 0 for k in CATEGORIES)
                )
                if route == "original":
                    self.assertEqual(schedule["changed_intervals"], 0)
                    self.assertFalse(
                        any(v["changed_components"] for v in fields.values())
                    )
                else:
                    self.assertEqual(schedule["changed_intervals"], count)
                    self.assertEqual(schedule["changed_stages"], ["return"])
                    self.assertLess(schedule["max_coordinate_change"], 4e-11)
                    self.assertLess(fields["u"]["peak_absolute_change"], 8e-15)
                    self.assertLess(
                        fields["plastic_slip"]["peak_absolute_change"], 1.45e-14
                    )

    def test_full_paths_and_stage_exceptions(self):
        routes = self.study["routes"] | {"reduced": self.reduced}
        self.assertEqual(set(routes), {"original", "alternate", "reduced"})
        for route, report in routes.items():
            self.assertTrue(report["finite_three_level_gate"])
            self.assertEqual(report["common_coordinates"], GRID * len(STAGES))
            self.assertEqual(len(report["fields"]), 22)
            self.assertEqual(report["meets_on_prefix"], 22)
            self.assertTrue(
                all(m["common"]["meets"] for m in report["fields"].values())
            )
            failed = {
                (s, k)
                for k, field in report["fields"].items()
                for s, part in field["by_stage"].items()
                if not part["meets"]
            }
            expected = {("geostatic", "void")}
            if route == "original":
                expected.add(("return", "plastic_dissipation"))
            elif route == "reduced":
                expected.update(
                    (s, k)
                    for s in ("open", "recontact", "reverse")
                    for k in ("accumulated", "plastic_slip")
                )
            self.assertEqual(failed, expected)

    def test_all_nine_cases(self):
        attempts = accepted = observations = internal = closing = 0
        for route, report in (self.study["routes"] | {"reduced": self.reduced}).items():
            self.assertEqual(set(report["levels"]), {str(n) for n in LEVELS})
            for n in LEVELS:
                job = report["levels"][str(n)]
                case = (
                    transfer_case(n)
                    if route == "reduced"
                    else path_case(route, n, refine_local=True)
                )
                self.assertEqual(saved_sha(case), job["input_sha256"])
                self.assertTrue(job["complete"])
                self.assertEqual(job["reassembly"]["measured"], GRID * len(STAGES))
                enforce(job["reassembly"]["maxima"])
                for s in job["stages"]:
                    self.assertLessEqual(s["attempts"], CAP)
                    self.assertEqual(s["last_accepted"], 1.0)
                    self.assertLessEqual(
                        max(s["max_slip_ratio"], s["max_work_ratio"]), 1.0
                    )
                attempts += job["attempts"]
                accepted += job["accepted"]
                audit = job["closing_audit"]
                counts = audit["counts"]
                observations += counts["linear"] + counts["quadratic"]
                internal += counts["interior"]
                self.assertEqual(
                    len(audit["accepted"]), 32 if route == "alternate" else 64
                )
                for e in audit["accepted"]:
                    self.assertFalse(e["candidate"])
                    self.assertLessEqual(e["edge_distance"], audit["minimum"])
                    closing += 1
        self.assertEqual(
            (attempts, accepted, observations, internal, closing),
            (51138, 47225, 2069, 1512, 480),
        )
