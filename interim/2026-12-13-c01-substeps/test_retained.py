"""Validate small retained summaries without the multi-gigabyte field streams."""

import json
import math
import unittest

import numpy as np
from carry import decompose
from profiles import GRID, LABELS, STAGES, previous, render
from uniform import HERE, ROUTES, read, sha
from balance import enforce


class Retained(unittest.TestCase):
    def test_raw_and_nested_totals(self):
        report = read(HERE / "report.json")
        carry = read(HERE / "carry.json")
        self.assertEqual(carry["study_sha256"], sha(HERE / "report.json"))
        attempts = accepted = points = 0
        for route in ROUTES:
            row = report["routes"][route]
            self.assertEqual(row["common_coordinates"], len(STAGES) * GRID)
            self.assertEqual(row["meets_on_prefix"], 11)
            self.assertFalse(row["finite_three_level_gate"])
            self.assertEqual(set(row["fields"]), set(LABELS))
            self.assertEqual(
                sum(field["common"]["meets"] for field in row["fields"].values()), 11
            )
            for entry in row["levels"].values():
                self.assertTrue(entry["complete"])
                self.assertEqual(
                    entry["accepted"], sum(s["accepted"] for s in entry["stages"])
                )
                self.assertEqual(
                    entry["attempts"], sum(s["attempts"] for s in entry["stages"])
                )
                for s in entry["stages"]:
                    self.assertLessEqual(s["attempts"], 1787)
                    self.assertEqual(
                        s["attempts"], s["accepted"] + sum(s["rejections"].values())
                    )
                    self.assertEqual(s["last_accepted"], 1)
                    self.assertLessEqual(
                        max(s["max_slip_ratio"], s["max_work_ratio"]), 1
                    )
                enforce(entry["reassembly"]["maxima"])
                points += entry["reassembly"]["measured"]
                accepted += entry["accepted"]
                attempts += entry["attempts"]
            spot = carry["routes"][route]
            self.assertEqual((spot["point"], spot["first_sample_closed"]), (4, 237))
            for name, metrics in spot["fields"].items():
                cosine = row["fields"][name]["common"]["cosine"]
                for value in [
                    math.fsum(metrics["terms"].values()),
                    math.fsum(metrics["by_point"]),
                    metrics["cosine"],
                ]:
                    self.assertAlmostEqual(value, cosine, 12)
        self.assertEqual((attempts, accepted, points), (32967, 30109, 10752))

    def test_carry_boundary(self):
        a = np.zeros((7 * GRID, 32))
        b = a.copy()
        c = a.copy()
        a[4 * GRID - 1 :, 4] = 2
        c[4 * GRID - 1 :, 4] = 1
        m = decompose((a, b, c))
        self.assertAlmostEqual(m["cosine"], -1.0)
        self.assertAlmostEqual(m["terms"]["carried_both"], -(3 * GRID) / (3 * GRID + 1))
        self.assertAlmostEqual(m["terms"]["changed_both"], 0.0)
        with self.assertRaises(ValueError):
            decompose((a, a, a))

    def test_local_refinement(self):
        record = read(HERE / "refined.json")
        base = read(HERE / "report.json")
        self.assertEqual(record["fixed_sha256"], sha(HERE / "report.json"))
        self.assertEqual(
            record["local_floor_by_level"], {"256": 8, "512": 16, "1024": 32}
        )
        self.assertEqual(record["build"], base["build"])
        self.assertEqual(record["routes"].keys(), base["routes"].keys())
        for route, row in record["routes"].items():
            self.assertEqual(
                row["levels"]["1024"], base["routes"][route]["levels"]["1024"]
            )
            self.assertEqual(row["common_coordinates"], len(STAGES) * GRID)
            self.assertEqual(set(row["fields"]), set(LABELS))
            self.assertEqual(
                sum(d["common"]["meets"] for d in row["fields"].values()),
                row["meets_on_prefix"],
            )
            self.assertEqual(
                row["finite_three_level_gate"], row["meets_on_prefix"] == 22
            )
            for n, item in row["levels"].items():
                self.assertTrue(item["complete"])
                self.assertEqual(item["reassembly"]["measured"], len(STAGES) * GRID)
                enforce(item["reassembly"]["maxima"])
                if n != "1024":
                    self.assertNotEqual(
                        item["input_sha256"],
                        base["routes"][route]["levels"][n]["input_sha256"],
                    )
                for s in item["stages"]:
                    self.assertEqual(s["last_accepted"], 1)
                    self.assertLessEqual(s["attempts"], 1787)
                    self.assertLessEqual(
                        max(s["max_slip_ratio"], s["max_work_ratio"]), 1
                    )
            self.assertEqual(
                {k for k, d in row["fields"].items() if not d["common"]["meets"]},
                {"plastic_slip", "accumulated"},
            )
        carry = read(HERE / "carry-refined.json")
        self.assertEqual(carry["study_sha256"], sha(HERE / "refined.json"))
        for route, item in carry["routes"].items():
            self.assertEqual((item["point"], item["first_sample_closed"]), (12, 236))
            for name, group in item["fields"].items():
                self.assertAlmostEqual(
                    math.fsum(group["terms"].values()),
                    record["routes"][route]["fields"][name]["common"]["cosine"],
                    12,
                )

    def test_endpoint_impact(self):
        base = read(HERE / "report.json")["routes"]["alternate"]
        result = read(HERE / "endpoint-impact.json")
        self.assertEqual(result["previous_report_sha256"], sha(HERE / "report.json"))
        self.assertFalse(result["finite_three_level_gate"])
        self.assertEqual(result["meets_on_prefix"], 11)
        self.assertEqual(result["common_coordinates"], len(STAGES) * GRID)
        self.assertEqual(
            {k: f["common"]["meets"] for k, f in result["fields"].items()},
            {k: f["common"]["meets"] for k, f in base["fields"].items()},
        )
        totals = [0, 0, 0]
        expected = {"256": 101, "512": 90, "1024": 88}
        self.assertEqual(result["levels"].keys(), expected.keys())
        for n, item in result["levels"].items():
            row = item["candidate"]
            self.assertTrue(row["complete"])
            enforce(row["reassembly"]["maxima"])
            for j, name in enumerate(("attempts", "accepted")):
                self.assertEqual(row[name], base["levels"][n][name])
                totals[j] += row[name]
            totals[2] += row["reassembly"]["measured"]
            s = item["schedule_comparison"]
            self.assertTrue(s["same_decisions"])
            self.assertFalse(item["same_schedule"])
            self.assertEqual(s["changed_stages"], ["return"])
            self.assertEqual(s["changed_intervals"], expected[n])
            self.assertTrue(0 < s["max_coordinate_change"] < 9e-12)
            for field in ("contact_status", "material_return"):
                self.assertEqual(item["differences"][field]["changed_components"], 0)
            slip = item["differences"]["plastic_slip"]
            self.assertTrue(0 < slip["peak_in_return"] < 1.096e-15)
        self.assertEqual(totals, [15891, 14703, 5376])

    def test_closure_trials(self):
        closed = read(HERE / "closure.json")
        joined = read(HERE / "combined.json")
        self.assertEqual(closed["build"]["baseline_sha256"], sha(HERE / "report.json"))
        self.assertEqual(joined["fixed_sha256"], sha(HERE / "closure.json"))
        self.assertEqual(joined["without_closure_sha256"], sha(HERE / "refined.json"))
        self.assertEqual(
            joined["local_floor_by_level"], {"256": 8, "512": 16, "1024": 32}
        )
        self.assertEqual(closed["build"], joined["build"])
        unique = {}
        for key, record, baseline, target in [
            ("closure", closed, "report.json", 11),
            ("combined", joined, "refined.json", 20),
        ]:
            parent = read(HERE / baseline)
            carry = read(HERE / ("carry-" + key + ".json"))
            self.assertEqual(carry["study_sha256"], sha(HERE / (key + ".json")))
            for route in ROUTES:
                group = record["routes"][route]
                self.assertEqual(
                    group["levels"]["1024"], closed["routes"][route]["levels"]["1024"]
                )
                self.assertEqual(group["common_coordinates"], len(STAGES) * GRID)
                self.assertEqual(group["meets_on_prefix"], target)
                self.assertFalse(group["finite_three_level_gate"])
                self.assertEqual(
                    sum(m["common"]["meets"] for m in group["fields"].values()), target
                )
                spot = carry["routes"][route]
                self.assertEqual((spot["point"], spot["first_sample_closed"]), (0, 236))
                for name in ("plastic_slip", "accumulated"):
                    row = group["fields"][name]["common"]
                    self.assertGreater(row["observed_order"], 0)
                    self.assertLess(row["cosine"], 0)
                    self.assertFalse(row["meets"])
                    terms = spot["fields"][name]
                    self.assertAlmostEqual(
                        math.fsum(terms["by_point"]), row["cosine"], 12
                    )
                    self.assertAlmostEqual(
                        math.fsum(terms["terms"].values()), row["cosine"], 12
                    )
                for n, item in group["levels"].items():
                    old = parent["routes"][route]["levels"][n]
                    self.assertEqual(item["input_sha256"], old["input_sha256"])
                    self.assertEqual(item["source_sha256"], old["source_sha256"])
                    self.assertTrue(item["complete"])
                    enforce(item["reassembly"]["maxima"])
                    self.assertEqual(item["reassembly"]["measured"], len(STAGES) * GRID)
                    checks = item["crossing_audit"]
                    self.assertGreater(checks["refinements"], 0)
                    self.assertLessEqual(checks["maximum_width"], 1 / (64 * int(n)))
                    self.assertEqual(
                        checks["point_crossings"], 64 if route == "original" else 32
                    )
                    self.assertEqual([s["stage"] for s in item["stages"]], list(STAGES))
                    for s in item["stages"]:
                        self.assertLessEqual(s["attempts"], 1787)
                        self.assertEqual(s["last_accepted"], 1)
                        self.assertLessEqual(
                            max(s["max_slip_ratio"], s["max_work_ratio"]), 1
                        )
                        self.assertEqual(
                            s["attempts"], s["accepted"] + sum(s["rejections"].values())
                        )
                    for name in ("attempts", "accepted"):
                        self.assertEqual(
                            item[name], sum(s[name] for s in item["stages"])
                        )
                    unique[item["trace_sha256"]] = item
        self.assertEqual(len(unique), 10)
        self.assertEqual(sum(e["attempts"] for e in unique.values()), 52236)
        self.assertEqual(sum(e["accepted"] for e in unique.values()), 46161)

    def test_one_sided_closing(self):
        record = read(HERE / "root.json")
        reference = read(HERE / "refined.json")
        self.assertEqual(record["build"]["refined_sha256"], sha(HERE / "refined.json"))
        self.assertEqual(record["build"]["proposal"], "same_side_closing")
        for key in (
            "mesh_sha256",
            "ground_sha256",
            "independent_limits",
            "local_floor_by_level",
        ):
            self.assertEqual(record[key], reference[key])
        carry = read(HERE / "carry-root.json")
        self.assertEqual(carry["study_sha256"], sha(HERE / "root.json"))
        attempts = accepted = crossings = observations = interior = 0
        for route in ROUTES:
            report = record["routes"][route]
            old = reference["routes"][route]
            self.assertEqual(report["common_coordinates"], GRID * len(STAGES))
            self.assertEqual(report["meets_on_prefix"], 22)
            self.assertTrue(report["finite_three_level_gate"])
            self.assertEqual(set(report["fields"]), set(LABELS))
            self.assertEqual(old["meets_on_prefix"], 20)
            unmet = set()
            for name, metric in report["fields"].items():
                self.assertTrue(metric["common"]["meets"])
                if name in ("contact_status", "material_return"):
                    self.assertEqual(metric["common"]["mismatches"], [0, 0])
                elif metric["common"]["trend"] != "identical":
                    self.assertGreater(metric["common"]["cosine"], 0)
                    self.assertGreater(metric["common"]["observed_order"], 0)
                self.assertEqual(list(metric["by_stage"]), list(STAGES))
                for step, row in metric["by_stage"].items():
                    self.assertEqual(row["points"], GRID)
                    if not row["meets"]:
                        unmet.add((step, name))
            expected = {("geostatic", "void")}
            if route == "original":
                expected.add(("return", "plastic_dissipation"))
            self.assertEqual(unmet, expected)
            for name in ("plastic_slip", "accumulated"):
                item = carry["routes"][route]["fields"][name]
                cosine = report["fields"][name]["common"]["cosine"]
                self.assertAlmostEqual(math.fsum(item["terms"].values()), cosine, 12)
                self.assertAlmostEqual(math.fsum(item["by_point"]), cosine, 12)
            self.assertEqual(set(report["levels"]), {"256", "512", "1024"})
            for n, job in report["levels"].items():
                a = job["closing_audit"]
                for k in ("source_sha256", "input_sha256"):
                    self.assertEqual(job[k], old["levels"][n][k])
                self.assertTrue(job["complete"])
                enforce(job["reassembly"]["maxima"])
                self.assertEqual(job["reassembly"]["measured"], GRID * len(STAGES))
                self.assertEqual(
                    job["attempts"], sum(s["attempts"] for s in job["stages"])
                )
                self.assertEqual(
                    job["accepted"], sum(s["accepted"] for s in job["stages"])
                )
                for s in job["stages"]:
                    self.assertLessEqual(s["attempts"], 1787)
                    self.assertEqual(s["last_accepted"], 1)
                    self.assertLessEqual(
                        max(s["max_slip_ratio"], s["max_work_ratio"]), 1
                    )
                attempts += job["attempts"]
                accepted += job["accepted"]
                observations += a["counts"]["linear"] + a["counts"]["quadratic"]
                interior += a["counts"]["interior"]
                self.assertEqual(len(a["accepted"]), 64 if route == "original" else 32)
                for e in a["accepted"]:
                    self.assertFalse(e["candidate"])
                    self.assertLessEqual(e["edge_distance"], a["minimum"])
                    self.assertAlmostEqual(
                        e["edge_distance"],
                        min(
                            abs(e["predicted"] - e["start"]),
                            abs(e["predicted"] - e["end"]),
                        ),
                        14,
                    )
                    crossings += 1
                if n == "1024":
                    effect = read(HERE / f"effect-{route}1024.json")
                    for k in ("input_sha256", "trace_sha256", "result_sha256"):
                        self.assertEqual(effect[k], job[k])
                    self.assertEqual(effect["crossing_observations"], a["counts"])
        self.assertEqual(
            (attempts, accepted, observations, interior, crossings),
            (33697, 31261, 1273, 934, 288),
        )

    def test_offline_review(self):
        html = (HERE / "review.html").read_text(encoding="utf8")
        payload = json.loads(
            html.split('<script id="study" type="application/json">')[1].split(
                "</script>"
            )[0]
        )
        self.assertEqual(render(payload), html)
        self.assertEqual(
            payload["report_sha256"],
            [
                sha(HERE / "report.json"),
                sha(HERE / "endpoint-impact.json"),
                sha(HERE / "refined.json"),
                sha(HERE / "closure.json"),
                sha(HERE / "combined.json"),
                sha(HERE / "root.json"),
            ],
        )
        report = read(HERE / "report.json")
        report["routes"]["corrected"] = read(HERE / "endpoint-impact.json")
        for study, prefix in (
            ("refined", "local_"),
            ("closure", "closed_"),
            ("combined", "both_"),
            ("root", "root_"),
        ):
            for route, entry in read(HERE / (study + ".json"))["routes"].items():
                report["routes"][prefix + route] = entry
        self.assertEqual(report["routes"].keys(), payload["routes"].keys())
        for route in report["routes"]:
            display = payload["routes"][route]
            old_sha, prior = previous(
                "alternate" if route == "corrected" else route.split("_")[-1]
            )
            self.assertEqual(display["previous_sha256"], old_sha)
            for job in display["jobs"]:
                raw = report["routes"][route]["levels"][str(job["n"])]
                if route == "corrected":
                    raw = raw["candidate"]
                self.assertEqual(job["accepted"], raw["accepted"])
                self.assertEqual(job["attempts"], raw["attempts"])
                self.assertEqual(
                    job["by_stage"], [s["attempts"] for s in raw["stages"]]
                )
                self.assertEqual(
                    job["residual"], raw["reassembly"]["maxima"]["force_residual_ratio"]
                )
            self.assertEqual(display["fields"].keys(), LABELS.keys())
            for k, m in display["fields"].items():
                self.assertEqual(m["previous"], prior[k])
                ref = report["routes"][route]["fields"][k]
                self.assertEqual(m["common"], ref["common"])
                for stage, d in zip(STAGES, m["stages"], strict=True):
                    for key, value in ref["by_stage"][stage].items():
                        if key != "points":
                            self.assertEqual(d[key], value)
