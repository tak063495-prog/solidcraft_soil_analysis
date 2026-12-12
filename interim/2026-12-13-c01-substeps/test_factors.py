import unittest

from balance import enforce
from closing_root import BRANCH, CONTROL, EVENT
from factors import GUARD, ORIGINAL, PREDICT, variant
from roots_audit import predict
from uniform import HERE, LEVELS, read, sha


class Factors(unittest.TestCase):
    def test_variant_keeps_one_branch(self):
        self.assertEqual(variant(BRANCH, "slope"), PREDICT)
        self.assertEqual(variant(BRANCH, "distance"), GUARD + ORIGINAL)
        for code, mode in ((BRANCH, "both"), ("", "slope"), (BRANCH * 2, "distance")):
            with self.assertRaises(ValueError):
                variant(code, mode)

    def test_disable_one_sided_formula_without_removing_quadratic(self):
        for gaps in ([2.25, -0.25, -1.25], [3.75, 0.75, -0.75]):
            linear, method = predict(gaps)
            self.assertEqual(method, "linear")
            quadratic, method = predict(gaps, one_sided=False)
            self.assertEqual(method, "quadratic")
            self.assertNotAlmostEqual(linear, quadratic)
            x = quadratic * 2
            a, b, c = gaps
            self.assertAlmostEqual(
                a + x * (b - a) + x * (x - 1) * (a - 2 * b + c) / 2, 0.0, 12
            )

    def test_paired_control(self):
        base = read(HERE / "transfer-baseline.json")
        full = read(HERE / "transfer.json")
        delta = read(HERE / "transfer-impact.json")
        baseline = base["build"]
        old = baseline["compiled"]
        current = read(HERE / "current.json")["build"]["compiled"]
        self.assertEqual(old.keys(), current.keys())
        self.assertEqual({k for k in old if current[k] != old[k]}, {EVENT, CONTROL})
        self.assertEqual(
            baseline["candidate_study_sha256"], sha(HERE / "transfer.json")
        )
        self.assertEqual(baseline["candidate_build_sha256"], full["build_sha256"])
        self.assertEqual(delta["candidate_sha256"], sha(HERE / "transfer.json"))
        self.assertEqual(delta["baseline_sha256"], sha(HERE / "transfer-baseline.json"))
        self.assertEqual(base["common_coordinates"], 1792)
        self.assertEqual(base["meets_on_prefix"], 20)
        self.assertFalse(base["finite_three_level_gate"])
        self.assertEqual(
            {k for k, r in base["fields"].items() if not r["common"]["meets"]},
            {"plastic_slip", "accumulated"},
        )
        for k in ("plastic_slip", "accumulated"):
            a, b = [r["fields"][k]["common"] for r in (base, full)]
            self.assertLess(a["cosine"], 0.0)
            self.assertGreater(b["cosine"], 0.0)
            self.assertGreater(a["observed_order"], b["observed_order"])
            self.assertGreater(a["fine_norm"], b["fine_norm"])
        accepted = attempts = 0
        for n in LEVELS:
            ctrl = base["levels"][str(n)]
            trial = full["levels"][str(n)]
            self.assertTrue(ctrl["complete"])
            enforce(ctrl["reassembly"]["maxima"])
            self.assertEqual(ctrl["reassembly"]["measured"], 1792)
            for key in ("source_sha256", "input_sha256"):
                self.assertEqual(ctrl[key], trial[key])
            for stage in ctrl["stages"]:
                self.assertLessEqual(stage["attempts"], 1787)
                self.assertLessEqual(
                    max(stage["max_slip_ratio"], stage["max_work_ratio"]), 1.0
                )
            accepted += ctrl["accepted"]
            attempts += ctrl["attempts"]
            change = delta["changes"][str(n)]
            a = change["reference_closings"]
            self.assertEqual(a["edge_threshold"], 1 / (n * 64))
            self.assertEqual(len(a["accepted"]), 64)
            self.assertNotIn("linear", a["counts"])
            self.assertLessEqual(
                max(x["edge_distance"] for x in a["accepted"]), a["edge_threshold"]
            )
            changes = change["fields"]
            self.assertEqual(len(changes), 22)
            self.assertEqual(
                {
                    r["first_changed_grid_index"]
                    for r in changes.values()
                    if r["changed_components"]
                },
                {998},
            )
            for key in ("material_return", "contact_status"):
                self.assertEqual(changes[key]["changed_components"], 0)
        self.assertEqual((attempts, accepted), (17760, 16059))

    def test_single_factor_records(self):
        old = read(HERE / "transfer-baseline.json")
        both = read(HERE / "transfer.json")
        candidate = read(HERE / "current.json")["build"]["compiled"]
        for mode in ("distance", "slope"):
            with self.subTest(mode=mode):
                record = read(HERE / f"factor-{mode}.json")
                self.assertEqual(record["mode"], mode)
                self.assertEqual(
                    record["baseline_sha256"], sha(HERE / "transfer-baseline.json")
                )
                self.assertEqual(
                    record["candidate_sha256"], sha(HERE / "transfer.json")
                )
                current = record["build"]["compiled"]
                for reference, changed in (
                    (old["build"]["compiled"], mode == "slope"),
                    (candidate, mode == "distance"),
                ):
                    self.assertEqual(current.keys(), reference.keys())
                    self.assertEqual(
                        {k for k in current if current[k] != reference[k]},
                        {CONTROL, EVENT} if changed else {CONTROL},
                    )
                r = record["study"]
                self.assertEqual(r["common_coordinates"], 1792)
                self.assertEqual(len(r["fields"]), 22)
                for n in LEVELS:
                    level = r["levels"][str(n)]
                    self.assertTrue(level["complete"])
                    for ref in (old, both):
                        for key in ("input_sha256", "source_sha256"):
                            self.assertEqual(level[key], ref["levels"][str(n)][key])
                    enforce(level["reassembly"]["maxima"])
                    self.assertEqual(level["reassembly"]["measured"], 1792)
                    self.assertEqual(len(level["stages"]), 7)
                    for stage in level["stages"]:
                        self.assertLessEqual(stage["attempts"], 1787)
                        self.assertLessEqual(
                            max(stage["max_slip_ratio"], stage["max_work_ratio"]), 1.0
                        )
                    audit = level["closing_audit"]
                    if mode == "slope":
                        self.assertGreater(audit["counts"]["linear"], 0)
                        self.assertEqual(audit["edge_threshold"], 1 / (n * 64))
                    else:
                        self.assertNotIn("linear", audit["counts"])
                        self.assertNotIn("edge_threshold", audit)
                    self.assertEqual(len(audit["accepted"]), 64)
                    self.assertLessEqual(
                        max(x["edge_distance"] for x in audit["accepted"]),
                        audit.get("edge_threshold", audit["minimum"]),
                    )
                    changes = record["changes"][str(n)]["fields"]
                    for key in ("material_return", "contact_status"):
                        self.assertEqual(changes[key]["changed_components"], 0)
                    self.assertEqual(
                        {
                            x["first_changed_grid_index"]
                            for x in changes.values()
                            if x["changed_components"]
                        },
                        {998},
                    )
                totals = tuple(
                    sum(level[k] for level in r["levels"].values())
                    for k in ("attempts", "accepted")
                )
                distance = mode == "distance"
                self.assertEqual(totals, (18292, 16027) if distance else (17477, 15987))
                self.assertEqual(r["finite_three_level_gate"], distance)
                self.assertEqual(r["meets_on_prefix"], 22 if distance else 20)
                missed = {k for k, f in r["fields"].items() if not f["common"]["meets"]}
                self.assertEqual(
                    missed, set() if distance else {"plastic_slip", "accumulated"}
                )
                stages = r["fields"]["u"]["by_stage"]
                failed = {
                    s: {
                        k
                        for k, f in r["fields"].items()
                        if not f["by_stage"][s]["meets"]
                    }
                    for s in stages
                }
                slip = {"plastic_slip", "accumulated"}
                self.assertEqual(failed["geostatic"], {"void"})
                self.assertEqual(failed["shear"], set())
                self.assertEqual(failed["open"], slip)
                self.assertEqual(
                    failed["recontact"],
                    set() if distance else slip | {"reaction", "jump"},
                )
                for stage in ("reverse", "reload"):
                    self.assertEqual(failed[stage], set() if distance else slip)
                self.assertEqual(
                    failed["return"], set() if distance else {"plastic_slip"}
                )
                for k in slip:
                    common = r["fields"][k]["common"]
                    self.assertEqual(common["cosine"] > 0, distance)
                    self.assertLess(
                        common["fine_norm"], old["fields"][k]["common"]["fine_norm"]
                    )
                    self.assertGreater(
                        common["fine_norm"], both["fields"][k]["common"]["fine_norm"]
                    )

    def test_distance_paired_paths(self):
        checks = read(HERE / "distance-paths.json")
        prior = read(HERE / "current.json")
        reduced = read(HERE / "factor-distance.json")
        self.assertEqual(checks["distance_sha256"], sha(HERE / "factor-distance.json"))
        self.assertEqual(checks["both_sha256"], sha(HERE / "current.json"))
        self.assertEqual(checks["build"], reduced["build"])
        for key in (
            "mesh_sha256",
            "ground_sha256",
            "independent_limits",
            "local_floor_by_level",
        ):
            self.assertEqual(checks[key], prior[key])
        self.assertEqual(set(checks["routes"]), {"original", "alternate"})
        for route, r in checks["routes"].items():
            with self.subTest(route=route):
                paired = prior["routes"][route]
                self.assertEqual(r["common_coordinates"], 1792)
                self.assertEqual(r["fields"].keys(), paired["fields"].keys())
                self.assertEqual(len(r["fields"]), 22)
                totals = [0, 0]
                for n in LEVELS:
                    key = str(n)
                    level = r["levels"][key]
                    old = paired["levels"][key]
                    for item in ("input_sha256", "source_sha256"):
                        self.assertEqual(level[item], old[item])
                    self.assertTrue(level["complete"])
                    self.assertEqual(level["reassembly"]["measured"], 1792)
                    enforce(level["reassembly"]["maxima"])
                    self.assertEqual(len(level["stages"]), 7)
                    for stage in level["stages"]:
                        self.assertEqual(stage["last_accepted"], 1.0)
                        self.assertLessEqual(stage["attempts"], 1787)
                        self.assertLessEqual(
                            max(stage["max_slip_ratio"], stage["max_work_ratio"]), 1.0
                        )
                    for i, k in enumerate(("attempts", "accepted")):
                        self.assertEqual(level[k], sum(s[k] for s in level["stages"]))
                        totals[i] += level[k]
                    audit = level["closing_audit"]
                    self.assertNotIn("linear", audit["counts"])
                    self.assertNotIn("edge_threshold", audit)
                    self.assertEqual(
                        len(audit["accepted"]), 64 if route == "original" else 32
                    )
                    for item in audit["accepted"]:
                        self.assertEqual(item["method"], "quadratic")
                        self.assertFalse(item["candidate"])
                        self.assertLessEqual(item["edge_distance"], audit["minimum"])
                    diff = r["changes_from_both"][key]
                    self.assertTrue(diff["complete"])
                    fields = diff["fields"]
                    self.assertEqual(fields.keys(), r["fields"].keys())
                    for category in ("material_return", "contact_status"):
                        self.assertEqual(fields[category]["changed_components"], 0)
                    changed = {
                        v["first_changed_grid_index"]
                        for v in fields.values()
                        if v["changed_components"]
                    }
                    self.assertEqual(changed, {1003})
                self.assertEqual(
                    totals, [18231, 16074] if route == "original" else [16618, 15285]
                )
                self.assertEqual(r["meets_on_prefix"], 22)
                self.assertEqual(
                    r["finite_three_level_gate"], r["meets_on_prefix"] == 22
                )
                self.assertEqual(
                    {k for k, f in r["fields"].items() if not f["common"]["meets"]},
                    set(),
                )
                failed = {
                    (s, k)
                    for k, f in r["fields"].items()
                    for s, t in f["by_stage"].items()
                    if not t["meets"]
                }
                self.assertEqual(
                    failed,
                    {("geostatic", "void"), ("return", "plastic_dissipation")}
                    if route == "original"
                    else {("geostatic", "void")},
                )
                for k in ("plastic_slip", "accumulated"):
                    self.assertGreater(
                        r["fields"][k]["common"]["fine_norm"],
                        paired["fields"][k]["common"]["fine_norm"],
                    )

    def test_trial_cost_on_all_three_paths(self):
        distance = read(HERE / "distance-paths.json")["routes"] | {
            "reduced": read(HERE / "factor-distance.json")["study"]
        }
        both = read(HERE / "current.json")["routes"] | {
            "reduced": read(HERE / "transfer.json")
        }

        def counts(series):
            return tuple(
                sum(e[k] for r in series.values() for e in r["levels"].values())
                for k in ("attempts", "accepted")
            )

        self.assertEqual(counts(distance), (53141, 47386))
        self.assertEqual(counts(both), (51138, 47225))
        for route in distance:
            self.assertEqual(
                distance[route]["common_coordinates"], both[route]["common_coordinates"]
            )
            self.assertTrue(distance[route]["finite_three_level_gate"])
            self.assertTrue(both[route]["finite_three_level_gate"])
            for key, case in distance[route]["levels"].items():
                self.assertGreater(
                    case["attempts"], both[route]["levels"][key]["attempts"]
                )
