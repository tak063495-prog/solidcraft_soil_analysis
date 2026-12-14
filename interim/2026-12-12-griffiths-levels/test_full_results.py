"""Ensure the summary cannot score an intermediate state or mask a missed target."""

import copy
import hashlib
import io
import unittest
import zipfile

from full_results import (
    BOUNDS,
    COST,
    FULL,
    HALF,
    MATERIAL,
    PAGE,
    PREFIX,
    STEPS,
    archive,
    indicators,
    map_svg,
    summary,
)
from secant_path import read


class ResultTests(unittest.TestCase):
    def test_invalid_metrics_cannot_be_hidden_by_another_plane(self):
        metrics = read(FULL)["full_displacement_metrics"]
        for value in (-1e-12, float("nan"), float("inf")):
            metrics["displacement_sample_relative_L2_per_depth"]["1.0"] = value
            with self.assertRaisesRegex(ValueError, "invalid displacement"):
                indicators(metrics)

    def test_failed_last_increment_is_not_an_accepted_linear_solve(self):
        cost = read(COST)
        rows = cost["gravity"]
        self.assertEqual(len(rows), 69)
        self.assertEqual(
            [(s["target"], s["outcome"]) for s in rows[-3:]],
            [(1, "gmres_limit"), (255 / 256, "accepted"), (1, "accepted")],
        )
        self.assertEqual(sum(s["solves"] for s in rows), 532)
        self.assertEqual(sum(s["iterations"] for s in rows), 222027)
        fail = rows[-3]["failed_linear_solve"]
        self.assertEqual(fail["iterations"], 3000)
        self.assertGreater(fail["true_relative_residual"], 1e-10)
        self.assertLessEqual(cost["max_linear_residual"], 1e-10)
        self.assertEqual(
            cost["linear_failures"]["iterations_including_completed"], 225027
        )
        self.assertEqual(read(FULL)["full"]["accepted_gmres"], 191332)

    def test_summary_is_bound_to_held_state_and_comparisons(self):
        checked = read(FULL)
        state = checked["full"]
        audit = hashlib.sha256(FULL.read_bytes()).hexdigest()
        half = hashlib.sha256(HALF.read_bytes()).hexdigest()
        one = read(
            FULL.parent.parent / "2026-12-13-slope-linear/full-gravity/level.json"
        )
        cases = {
            "one": {"metrics": one},
            "reflected": {
                "metrics": read(HALF)["reflected_diagnostic_only"],
                "audit": half,
            },
            "full": {
                "metrics": checked["full_displacement_metrics"],
                "audit": audit,
                "gap_um": [checked["reference_three"]["gap_mm"] * 1000],
            },
        }
        frame = {
            "source": state["source"]["generation"],
            "gravity": state["progress"],
            "metrics": checked["full_displacement_metrics"],
            "audit": audit,
            "residual": state["measured"]["relative_force"],
            "accepted": len(state["accepted"]),
            "rejected": len(state["rejected"]),
            "material": read(MATERIAL),
            "same_steps": checked["at_same_load"]["same_steps"],
        }
        inputs = [cases, frame, read(BOUNDS), read(COST), read(STEPS)]
        result = summary(*inputs)
        self.assertEqual(
            [result["full_" + m] for m in ("l2", "max", "gap")],
            ["2.4170%", "5.9622%", "0.9426%"],
        )
        self.assertEqual(result["one_gap"], "1.7537%")
        self.assertEqual(
            (result["within"], result["unresolved"], result["exceeded"]),
            ("1,600", 0, 0),
        )
        self.assertIsNone(checked["benchmark_verdict"])
        page = PAGE.read_text(encoding="utf8")
        for text in ("全幅 1 層の奥行き差は未達", "空間収束と安全率は未確認", audit):
            self.assertIn(text, page)
        for i, fields in (
            (1, {"source": "stopped"}),
            (1, {"gravity": 255 / 256}),
            (1, {"residual": 1.000001e-8}),
            (2, {"source_sha256": half}),
            (2, {"benchmark_verdict": "pass"}),
            (
                2,
                {
                    "supplemental_1pct": {
                        "within": 1599,
                        "unresolved": [],
                        "exceeded": [],
                    }
                },
            ),
            (3, {"hold": {**inputs[3]["hold"], "outcome": "gmres_limit"}}),
            (3, {"max_linear_residual": 1.000001e-10}),
            (4, {"matched_attempts": 68}),
        ):
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                modified = copy.deepcopy(inputs)
                modified[i].update(fields)
                summary(*modified)

    def test_thresholds_are_applied_before_rounding(self):
        scores = copy.deepcopy(read(HALF)["reflected_diagnostic_only"])
        scores["depth_displacement_variation_over_max"] = 0.01
        scores["maximum_displacement_error_over_reference_max"] = 0.1
        scores["displacement_sample_relative_L2_per_depth"]["1.0"] = 0.05
        self.assertEqual(indicators(scores), (0.05, 0.1, 0.01))
        for key in (
            "depth_displacement_variation_over_max",
            "maximum_displacement_error_over_reference_max",
        ):
            altered = copy.deepcopy(scores)
            altered[key] += 1e-12
            with self.assertRaisesRegex(ValueError, "targets"):
                indicators(altered)
        scores["displacement_sample_relative_L2_per_depth"]["1.0"] += 1e-12
        with self.assertRaisesRegex(ValueError, "targets"):
            indicators(scores)

    def test_map_keeps_reference_numbers_and_shows_only_finite_sites(self):
        sites = [[31, 0.5]] * 661
        gaps = [1] * 661
        gaps[101] = 2
        svg, node = map_svg(sites, gaps)
        self.assertEqual(node, 102)
        self.assertEqual(svg.count("<title>"), 661)
        self.assertIn("節点 102　2.000000 µm", svg)
        with self.assertRaisesRegex(ValueError, "comparison sites"):
            map_svg(sites, gaps[:-1])
        gaps[102] = float("nan")
        with self.assertRaisesRegex(ValueError, "comparison sites"):
            map_svg(sites, gaps)

    def test_zip_has_one_root_and_checks_every_payload(self):
        files = {"index.html": b"start", "records/a.json": b"{}"}
        raw = archive(files)
        self.assertEqual(raw, archive(files))
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            self.assertIsNone(z.testzip())
            hashes = z.read(PREFIX + "SHA256.txt").decode().splitlines()
            self.assertEqual(len(hashes), len(files))
            for row in hashes:
                digest, name = row.split("  ")
                self.assertEqual(z.read(PREFIX + name), files[name])
                self.assertEqual(digest, hashlib.sha256(files[name]).hexdigest())
