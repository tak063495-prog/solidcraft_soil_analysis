"""Portable checks for the Windows trial's data selection and result comparison."""

import base64
import csv
import gzip
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import check_trial, trial_slope
from scripts import trial_pack as pack


class AllStages(unittest.TestCase):
    @staticmethod
    def examples():
        examples = []
        for index, (name, spec) in enumerate(pack.SAMPLES.items()):
            deck = (pack.EXAMPLES / (spec[3][-1] + ".json")).read_bytes()
            stages = [
                "initial_equilibrated",
                *[s["name"] for s in json.loads(deck)["stages"]],
            ]
            keys = [
                "frame_index",
                "active_elements",
                "active_nodes",
                "max_total_norm_mm",
                "max_total_norm_node",
                "min_total_z_mm",
                "min_total_z_node",
                "independent_relative_force_residual",
            ]
            if index >= 2:
                keys += [
                    "active_joint_m2",
                    "opening_percent",
                    "sliding_percent",
                    "effective_contact_kpa",
                ]
            frames = []
            stream = io.StringIO(newline="")
            out = csv.writer(stream)
            out.writerow(keys)
            for i, stage in enumerate(stages):
                row = dict.fromkeys(keys, 0)
                row.update(
                    frame_index=i,
                    max_total_norm_mm=0.1234567890123456,
                    min_total_z_mm=-1.5,
                )
                if index >= 2 and i == 2:
                    row["effective_contact_kpa"] = None
                frames.append(dict(row, name=stage))
                out.writerow(row.values())
            examples.append(
                {
                    "id": name,
                    "frames": frames,
                    "downloads": {
                        "stage-summary.csv": base64.b64encode(
                            stream.getvalue().encode()
                        ),
                        "stages.json": base64.b64encode(deck),
                    },
                }
            )
        return examples

    def test_join_keeps_zero_blank_decimal_and_order(self):
        raw = pack.all_stages_csv(self.examples())
        self.assertTrue(raw.startswith(b"\xef\xbb\xbf"))
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        self.assertEqual([r["position"] for r in rows], list(map(str, range(1, 30))))
        self.assertEqual(rows[0]["sample_title"], "載荷と除荷")
        self.assertEqual(rows[0]["active_joint_m2"], "")
        self.assertEqual(rows[6]["effective_contact_kpa"], "0")
        self.assertEqual(rows[8]["effective_contact_kpa"], "")
        self.assertEqual(rows[-1]["stage"], "hydrostatic_reset")
        self.assertEqual(rows[-1]["max_total_norm_mm"], "0.1234567890123456")

    def test_rejects_changed_data(self):
        for change in (
            lambda s: s.reverse(),
            lambda s: s[1]["frames"].pop(),
            lambda s: s[3]["frames"][2].update(name="reverse"),
            lambda s: s[2]["frames"][2].update(effective_contact_kpa=0),
            lambda s: s[4]["frames"][0].update(max_total_norm_mm=float("nan")),
        ):
            samples = self.examples()
            change(samples)
            with self.assertRaises(ValueError):
                pack.all_stages_csv(samples)


class SlopeViewer(unittest.TestCase):
    def test_pack_and_check_all_displacements_without_the_solver(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            dest = root / "slope"
            trial_slope.include(pack.SLOPE, dest)
            (root / "index.html").write_bytes(
                (pack.HERE / "trial_home.html").read_bytes()
            )
            fine = check_trial.fine_files(root)
            self.assertEqual(
                set(fine),
                {
                    "fine-section.html",
                    "fine-compare.html",
                    "full-results.html",
                    "full-view.html",
                    "error-change.html",
                    "depth-variance.html",
                },
            )
            legacy = dict(
                trial_slope.fine_reports(
                    (dest / "index.html").read_bytes(), independent=False
                )
            )
            self.assertEqual(set(legacy), {"fine-section.html", "fine-compare.html"})
            for name in ("full-view.html", "error-change.html"):
                self.assertEqual(
                    fine["full-results.html"].count(f'href="{name}"'.encode()), 1
                )
            for name, content in fine.items():
                self.assertEqual((dest / name).read_bytes(), content)
            info, sites, raw = check_trial.slope_catalog(root)
            self.assertEqual(len(raw), 29 * 3321 * 3 * 2 * 8)
            self.assertEqual(len(sites), 3321)
            self.assertEqual(sum(p["ref"] is not None for p in sites), 661)
            self.assertEqual(info["steps"][0]["step"], 4068)
            self.assertEqual(info["steps"][-1]["step"], 4096)
            self.assertEqual(info["scores"]["five_percent_verdict"], "pass")
            self.assertFalse(info["scores"]["depth_variation_passed"])
            with self.assertRaises(FileExistsError):
                trial_slope.include(pack.SLOPE, dest)
            (dest / "held-nodes.html").write_bytes(b"changed")
            with self.assertRaises(AssertionError):
                check_trial.slope_catalog(root)

    def test_fine_pages_require_matching_content_and_navigation(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory)
            home = trial_slope.TEMPLATE.read_bytes()
            pages = dict(trial_slope.fine_reports(home))
            for name, raw in pages.items():
                (source / name).write_bytes(raw.replace(b"\n", b"\r\n"))
            self.assertEqual(dict(trial_slope.fine_reports(home, source)), pages)
            for name, raw in pages.items():
                with self.subTest(name=name):
                    link = f'href="{name}"'.encode()
                    for bad_home in (home.replace(link, b""), home + link):
                        with self.assertRaisesRegex(
                            ValueError, "wrong slope navigation"
                        ):
                            dict(trial_slope.fine_reports(bad_home, source))
                    (source / name).write_bytes(b"changed")
                    with self.assertRaisesRegex(ValueError, "slope data changed"):
                        dict(trial_slope.fine_reports(home, source))
                    (source / name).write_bytes(raw)

    def test_mixed_history_and_coordinate_map_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            layout = root / "depth-sites.json.gz"
            info = (pack.SLOPE / "depth-history.json").read_bytes()
            (root / "depth-history.json").write_bytes(info)
            layout.write_bytes(gzip.compress(b"[]"))
            with self.assertRaisesRegex(ValueError, "site layout"):
                trial_slope.reconstruct(root)
            layout.write_bytes((pack.SLOPE / layout.name).read_bytes())
            gravity = root / "accepted-gravity"
            gravity.mkdir()
            wrong = pack.SLOPE / "accepted-gravity/4069/absolute.bin.gz"
            (gravity / "4068-old.bin.gz").write_bytes(wrong.read_bytes())
            with self.assertRaisesRegex(ValueError, "4068-old"):
                trial_slope.reconstruct(root)

    def test_layout_rejects_duplicates_and_wrong_support(self):
        original = json.loads(
            gzip.decompress((pack.SLOPE / "depth-sites.json.gz").read_bytes())
        )
        with self.assertRaisesRegex(ValueError, "duplicate"):
            trial_slope.field_order(original + [original[0]])
        with self.assertRaisesRegex(ValueError, "missing"):
            trial_slope.field_order(original[1:])
        original[0]["fixed"][0] = not original[0]["fixed"][0]
        with self.assertRaisesRegex(ValueError, "free components"):
            trial_slope.field_order(original)


class ContactComparison(unittest.TestCase):
    def setUp(self):
        self.pair = []
        for label in ("WetCycle", "WetRefined"):
            names = pack.SAMPLES[label][3]
            files = {
                Path(key).name: base64.b64encode(
                    (pack.EXAMPLES / f"{source}.json").read_bytes()
                ).decode()
                for key, source in zip(pack.INPUTS, names, strict=True)
            }
            data = json.loads(base64.b64decode(files["stages.json"]))
            stages = ["initial_equilibrated"] + [s["name"] for s in data["stages"]]
            frames = [
                dict(
                    name=name,
                    frame_index=i,
                    **{k: 0.0 for k, _, _ in pack.CONTACT_METRICS},
                )
                for i, name in enumerate(stages)
            ]
            self.pair.append({"id": label, "downloads": files, "frames": frames})

    def test_fixed_sign_and_unrounded_values(self):
        self.pair[0]["frames"][2]["opening_percent"] = 80
        self.pair[1]["frames"][2]["opening_percent"] = 55
        self.pair[1]["frames"][2]["max_total_norm_mm"] = 1e-10
        # Displaying the finer history first must not reverse the comparison.
        payload = pack.contact_pair(self.pair[::-1])
        rows = list(
            csv.DictReader(base64.b64decode(payload["csv"]).decode().splitlines())
        )
        self.assertEqual(len(rows), 35)
        opened = {r["metric"]: r for r in rows if r["stage"] == "open"}
        self.assertEqual(opened["opening_percent"]["difference_unit"], "pp")
        self.assertEqual(float(opened["opening_percent"]["refined_minus_cycle"]), -25)
        self.assertEqual(
            float(opened["max_total_norm_mm"]["refined_minus_cycle"]), 1e-10
        )

    def test_mismatches(self):
        for key, value in (
            ("name", "other"),
            ("frame_index", 1),
            ("opening_percent", None),
            ("effective_contact_kpa", float("nan")),
        ):
            with self.subTest(key=key):
                f = self.pair[1]["frames"][2]
                with patch.dict(f, {key: value}), self.assertRaises(ValueError):
                    pack.contact_pair(self.pair)
        self.pair[0]["frames"].pop()
        with self.assertRaises(ValueError):
            pack.contact_pair(self.pair)

    def test_load_and_geometry(self):
        files = self.pair[0]["downloads"]
        with patch.dict(files, {"mesh.json": "changed"}), self.assertRaises(ValueError):
            pack.contact_pair(self.pair)
        case = json.loads(base64.b64decode(files["stages.json"]))
        case["stages"][0]["target_factor"] += 0.01
        files["stages.json"] = base64.b64encode(json.dumps(case).encode())
        with self.assertRaises(ValueError):
            pack.contact_pair(self.pair)


class Trial(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.dest = root / "export"
        self.job = root / "Column"
        (self.job / "ground").mkdir(parents=True)
        self.spec = pack.SAMPLES["Column"]
        for source, example in zip(pack.INPUTS, self.spec[3], strict=True):
            (self.job / source).write_bytes(
                (pack.EXAMPLES / (example + ".json")).read_bytes()
            )
        count = len(json.loads((self.job / "ground/mesh.json").read_bytes())["nodes"])
        self.reference = [[0, 0, -0.002] for _ in range(count)]
        result = json.dumps(
            {
                "complete": True,
                "reference_displacement_m": self.reference,
                "frames": [
                    {"name": "example", "state": {"displacement_m": self.reference}}
                ],
            }
        ).encode()
        (self.job / "stage-results.json").write_bytes(result)
        self.model = {
            "solver": "known",
            "result": pack.sha(result),
            "pages": [{"label": "応力経路"}],
            "frames": [
                {
                    "name": "example",
                    "active_nodes": count,
                    "frame_index": 0,
                    "max_total_norm_node": 0,
                    "max_total_norm_mm": 2,
                    "min_total_z_node": 0,
                    "min_total_z_mm": -2,
                }
            ],
            "attempts": {"accepted": 2, "rejected": 1},
            "csv": {"stage-summary.csv": "a,b\n1,2\n"},
        }
        (self.job / "report.html").write_bytes(pack.stage_report.render(self.model))

    def collect(self, solver="known"):
        with patch.object(pack.stage_report, "collect", return_value=self.model):
            return pack.collect(self.job, self.spec, solver, self.dest)

    def test_time_only(self):
        data = b'{\n  "elapsed_seconds": 2e-7,\n  "residual": 1.1,\n  "elapsed_seconds": 0.42\n}'
        replacement = data.replace(b"2e-7", b"1.2e+3").replace(b"0.42", b"6")
        self.assertEqual(pack.fingerprint(data), pack.fingerprint(replacement))
        self.assertNotEqual(
            pack.fingerprint(data), pack.fingerprint(data.replace(b"1.1", b"1.2"))
        )
        self.assertNotEqual(
            pack.fingerprint(data), pack.fingerprint(data.replace(b"0.42", b"null"))
        )

    def test_report_retains_the_verified_data(self):
        sample = self.collect()
        self.assertEqual(sample["displacements_m"], [self.reference])
        for name, data in sample["downloads"].items():
            self.assertEqual(
                base64.b64decode(data, validate=True), (self.dest / name).read_bytes()
            )
        reader = (self.dest / "report.html").read_bytes()
        self.assertIn(b"URLSearchParams", reader)
        # Only the two visible identifiers may change before the stage link.
        verified = (self.job / "report.html").read_bytes().split(b"</body></html>")[0]
        expected = verified.replace(
            "<title>施工レポート | SolidCraft</title>".encode(),
            "<title>Column · 1.00 kPa</title>".encode(),
        ).replace(
            "<h1>施工レポート</h1>".encode(),
            "<h1>Column · 1.00 kPa</h1>".encode(),
        )
        self.assertTrue(reader.startswith(expected))

    def test_swapped_case(self):
        (self.job / "stages.json").write_bytes(
            (pack.EXAMPLES / "stages-joint-water-cycle.json").read_bytes()
        )
        with self.assertRaisesRegex(ValueError, "unexpected input"):
            self.collect()

    def test_solver_and_report_must_match(self):
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.collect("another")
        (self.job / "report.html").write_text("changed", encoding="utf8")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.collect()

    def test_result_must_match(self):
        (self.job / "stage-results.json").write_bytes(b'{"complete":false}')
        with self.assertRaisesRegex(ValueError, "incomplete or changed"):
            self.collect()

    def test_no_existing_output(self):
        for name in ("trial", "trial.zip"):
            with self.subTest(name=name):
                root = self.job / name.split(".")[0]
                item = self.job / name
                item.write_bytes(b"existing")
                with self.assertRaisesRegex(ValueError, "new output"):
                    pack.pack(self.job, self.job, root, None)
                self.assertEqual(item.read_bytes(), b"existing")
                item.unlink()
