"""Pressure sweep semantics independent of the Windows launcher."""

import csv
import io
import json
import unittest
from copy import deepcopy

from scripts import trial_pack as pack
from scripts import trial_pressure as pressure


class DeckTests(unittest.TestCase):
    def setUp(self):
        self.raw = (pack.EXAMPLES / (pack.COLUMN + ".json")).read_bytes()

    def test_only_first_load_changes(self):
        expected = json.loads(self.raw)
        for tick in pressure.TICKS:
            actual = pressure.deck(self.raw, tick)
            expected["stages"][0]["target_pressure_kpa"] = tick / 4
            self.assertEqual(json.loads(actual), expected)
            if tick == 4:
                self.assertEqual(actual, self.raw)

    def test_out_of_range_and_nonintegral(self):
        for tick in (0, -1, 21, True, 1.5, 4.0, "4"):
            with self.subTest(tick=tick), self.assertRaises(ValueError):
                pressure.deck(self.raw, tick)

    def test_changed_schedule(self):
        for part, replacement in (
            (b"small_reload", b"small_unload"),
            (b'"target_pressure_kpa": 0.0', b'"target_pressure_kpa": 1.0'),
            (b'"target_pressure_kpa": 1.0', b'"target_pressure_kpa": 1.01'),
        ):
            with self.subTest(part=part), self.assertRaises(ValueError):
                pressure.deck(self.raw.replace(part, replacement), 3)


class DetailTests(unittest.TestCase):
    template = (
        b"<title>Title</title><body><h1>Header</h1><main>data</main></body></html>"
    )

    def test_titles_identify_the_sample_and_pressure(self):
        for key in pressure.COLUMNS:
            for tick in pressure.TICKS:
                report = pack.trial_reader(self.template, key, tick).decode()
                for tag in ("title", "h1"):
                    self.assertIn(f"<{tag}>{key} · {tick / 4:.2f} kPa</{tag}>", report)
                self.assertIn("<main>data</main>", report)
                self.assertIn('get("step")', report)

    def test_refuses_unknown_load_or_column(self):
        for key, tick in (
            ("WetCycle", 1),
            ("Column", False),
            ("Column", 21),
            ("MccColumn", 4.0),
        ):
            with self.assertRaises(ValueError):
                pack.trial_reader(self.template, key, tick)

    def test_refuses_changed_heading_structure(self):
        for invalid in (b"", b"<h1>", b"<h1>1</h1><h1>2</h1>", b"</h1><h1>"):
            template = self.template.replace(b"<h1>Header</h1>", invalid)
            with self.assertRaises(ValueError):
                pack.trial_reader(template, "Column")


class MeasurementTests(unittest.TestCase):
    def setUp(self):
        self.result = {
            "complete": True,
            "failure_reason": None,
            "reference_displacement_m": [[0, 0, -0.01]] * 5,
            "case": {"settings": {"relative_force_tolerance": 1e-8}},
            "frames": [],
            "attempts": [
                {"accepted": True},
                {"accepted": False, "committed_state_unchanged_on_rejection": True},
                {"accepted": True},
            ],
        }
        self.verification = {
            "vtu_roundtrip": "passed",
            "raw_integration_point_roundtrip": "passed",
            "frames": [],
        }
        for name, p, dz in zip(
            pressure.NAMES, [0, 2.25, 0], [0, -0.0003, -0.00012], strict=True
        ):
            # Surface nodes move unequally. Node 4 is deliberately not on top.
            u = [[0, 0, -0.01 + f * dz] for f in (0.0, 1.0, 1.0, 2.0, 9.0)]
            self.result["frames"].append(
                {
                    "state": {"displacement_m": u, "surface_pressure_kpa": p},
                    "name": name,
                    "relative_force_residual": 1e-11,
                    "monitors": {
                        "surface": {"active_node_count": 4, "mean_displacement_z_m": dz}
                    },
                }
            )
            self.verification["frames"].append(
                {"stage": name, "independent_force_residual": 1e-10}
            )

    def read(self):
        return pressure.measure(self.result, self.verification, [0, 1, 2, 3], 2.25)

    def test_direction_and_reference(self):
        row = self.read()
        self.assertAlmostEqual(row["loaded_mm"], 0.3)
        self.assertAlmostEqual(row["remaining_mm"], 0.12)
        self.assertAlmostEqual(row["rebound_mm"], 0.18)
        self.assertEqual(row["rejected"], 1)
        self.assertEqual(row["accepted"], 2)
        self.assertEqual(row["maximum_force_ratio"], 1e-10)

    def test_missing_and_reordered_states(self):
        self.result["frames"].reverse()
        with self.assertRaises(ValueError):
            self.read()
        self.result["frames"].reverse()
        self.verification["frames"].pop()
        with self.assertRaises(ValueError):
            self.read()

    def test_swapped_monitor_sign_or_node(self):
        self.result["frames"][1]["monitors"]["surface"]["mean_displacement_z_m"] *= -1
        with self.assertRaisesRegex(ValueError, "monitor"):
            self.read()
        with self.assertRaisesRegex(ValueError, "top"):
            pressure.measure(self.result, self.verification, [0, 1, 2, 2], 2.25)

    def test_force_limit_is_not_relaxed(self):
        for ratio in (1.0001e-8, -1, float("inf"), float("nan")):
            self.verification["frames"][-1]["independent_force_residual"] = ratio
            with self.subTest(ratio=ratio), self.assertRaisesRegex(ValueError, "force"):
                self.read()

    def test_cannot_relax_configuration(self):
        self.result["case"]["settings"]["relative_force_tolerance"] = 1e-6
        with self.assertRaisesRegex(ValueError, "tolerance"):
            self.read()

    def test_vtu_and_raw_points_required(self):
        for flag in ("vtu_roundtrip", "raw_integration_point_roundtrip"):
            changed = deepcopy(self.verification)
            changed[flag] = "failed"
            with self.assertRaises(ValueError):
                pressure.measure(self.result, changed, [0, 1, 2, 3], 2.25)

    def test_rejection_must_preserve_parent(self):
        self.result["attempts"][1]["committed_state_unchanged_on_rejection"] = False
        with self.assertRaisesRegex(ValueError, "attempt"):
            self.read()

    def test_csv_and_embedded_content(self):
        data = {
            k: [self.read() | {"deck": "</script><script>test"}]
            for k in pressure.COLUMNS
        }
        rows = list(csv.DictReader(io.StringIO(pressure.table(data).decode())))
        self.assertEqual([r["sample"] for r in rows], list(pressure.COLUMNS))
        self.assertEqual(float(rows[0]["rebound_mm"]), self.read()["rebound_mm"])
        self.assertNotIn(b"</script><script>test", pressure.render(data))
