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
            ],
        )
        report = read(HERE / "report.json")
        report["routes"]["corrected"] = read(HERE / "endpoint-impact.json")
        for route, entry in read(HERE / "refined.json")["routes"].items():
            report["routes"]["local_" + route] = entry
        self.assertEqual(report["routes"].keys(), payload["routes"].keys())
        for route in report["routes"]:
            display = payload["routes"][route]
            old_sha, prior = previous(
                "alternate" if route == "corrected" else route.split("_")[-1]
            )
            self.assertEqual(display["previous_sha256"], old_sha)
            self.assertEqual(display["fields"].keys(), LABELS.keys())
            for k, m in display["fields"].items():
                self.assertEqual(m["previous"], prior[k])
                ref = report["routes"][route]["fields"][k]
                self.assertEqual(m["common"], ref["common"])
                for stage, d in zip(STAGES, m["stages"], strict=True):
                    for key, value in ref["by_stage"][stage].items():
                        if key != "points":
                            self.assertEqual(d[key], value)
