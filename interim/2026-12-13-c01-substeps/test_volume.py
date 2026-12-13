import unittest
from decimal import Decimal, localcontext

import numpy as np
from uniform import HERE, LEVELS, read, sha
from volume_audit import reconstruct, seed, volumes
from volume_update import NEW, OLD, candidate


class VolumeTests(unittest.TestCase):
    def test_one_change(self):
        self.assertEqual(candidate(b"lead" + OLD + b"tail"), b"lead" + NEW + b"tail")
        for invalid in [OLD + OLD, NEW, b""]:
            with self.assertRaisesRegex(ValueError, "unexpected"):
                candidate(invalid)

    def test_same_trace_and_engineering_shear(self):
        a = np.zeros((2, 4, 6))
        a[0, 0, :3] = [1e-5, 1e-5, 0]
        a[0, 1, :3] = [0, 0, 2e-5]
        a[0, 2, :3] = [-1e-5, 0, -1e-5]
        a[..., 3:] = 0.3
        e0 = seed()
        values = reconstruct(a, e0)
        self.assertEqual(values[0, 0], values[0, 1])
        self.assertGreater(values[0, 0], e0)
        self.assertLess(values[0, 2], e0)
        self.assertEqual(values[0, 3], e0)
        np.testing.assert_array_equal(values[1], e0)
        with localcontext() as ctx:
            ctx.prec = 60
            expected = (1 + Decimal(e0)) * Decimal.from_float(2e-5).exp() - 1
            self.assertAlmostEqual(values[0, 0], float(expected), places=15)

    def test_incomplete(self):
        for a in (np.zeros((3, 2)), np.zeros((1, 1, 5)), np.full((2, 1, 6), np.nan)):
            with self.assertRaisesRegex(ValueError, "invalid strain"):
                reconstruct(a, 0.7)
        with self.assertRaisesRegex(ValueError, "three histories"):
            volumes([])

    def test_observed_control_unchanged(self):
        record = read(HERE / "volume-control.json")
        source = read(HERE / "current.json")
        self.assertEqual(record["source_sha256"], sha(HERE / "current.json"))
        self.assertTrue(record["identical_routes"])
        for route in source["routes"].values():
            stage = route["fields"]["void"]["by_stage"]["geostatic"]
            self.assertFalse(stage["meets"])
            for key, value in record["stored"].items():
                self.assertEqual(value, stage[key])
        self.assertEqual(record["stored"]["trend"], "withheld")
        for key in ("coarse_norm", "fine_norm"):
            self.assertLess(record["reconstructed"][key], record["stored"][key] * 0.001)
        previous = 0
        for n in LEVELS:
            point = record["levels"][str(n)]
            self.assertEqual(point["points"], 256 * 324)
            self.assertEqual(point["sample"], 256)
            self.assertGreater(point["norm"], previous)
            previous = point["norm"]

    def test_volume_increment_comparison(self):
        record = read(HERE / "volume-comparison.json")
        source = read(HERE / "current.json")
        self.assertEqual(record["baseline"], read(HERE / "volume-control.json"))
        self.assertNotEqual(record["driver_sha256"], source["build"]["driver_sha256"])
        self.assertNotEqual(
            record["material_sha256"], source["build"]["compiled"]["src/mc.rs"]
        )
        self.assertEqual(record["common_coordinates"], 1792)
        self.assertEqual(record["meets_on_prefix"], 22)
        self.assertTrue(record["finite_three_level_gate"])
        self.assertEqual(
            record["original_exceptions"],
            {"void": ["geostatic"], "plastic_dissipation": ["return"]},
        )
        self.assertEqual(record["observed_exceptions"], record["original_exceptions"])
        self.assertEqual(
            record["candidate"]["reconstructed"], record["baseline"]["reconstructed"]
        )
        for key, minimum in (("coarse_norm", 120), ("fine_norm", 240)):
            self.assertGreater(
                record["baseline"]["stored"][key] / record["candidate"]["stored"][key],
                minimum,
            )
        self.assertLess(record["candidate"]["stored"]["cosine"], 0)
        self.assertFalse(record["fields"]["void"]["by_stage"]["geostatic"]["meets"])
        self.assertEqual(set(record["levels"]), set(map(str, LEVELS)))
        for n, level in record["levels"].items():
            ref = source["routes"]["original"]["levels"][n]
            self.assertTrue(level["complete"])
            self.assertIsNone(level["stop"])
            for key in ("input_sha256", "source_sha256", "attempts", "accepted"):
                self.assertEqual(level[key], ref[key])
            for k, limit in source["independent_limits"].items():
                self.assertLessEqual(level["reassembly"]["maxima"][k], limit)
            changes = record["comparisons"][n]
            self.assertTrue(changes["schedule"]["same_decisions"])
            self.assertEqual(changes["schedule"]["changed_intervals"], 0)
            self.assertEqual(len(changes["fields"]), 22)
            self.assertEqual(
                [k for k, v in changes["fields"].items() if v["changed_components"]],
                ["void"],
            )
            self.assertLess(record["candidate"]["levels"][n]["max_absolute"], 7e-15)

    def test_total_reference_result(self):
        record = read(HERE / "reference-volume.json")
        prior = read(HERE / "volume-comparison.json")
        source = read(HERE / "current.json")
        compiled = source["build"]["compiled"]
        self.assertEqual(record["material_sha256"], compiled["src/mc.rs"])
        self.assertNotEqual(record["stage_sha256"], compiled["src/stages.rs"])
        self.assertEqual(record["baseline"], prior["baseline"])
        self.assertEqual(record["original_exceptions"], prior["observed_exceptions"])
        self.assertEqual(
            record["observed_exceptions"], {"plastic_dissipation": ["return"]}
        )
        self.assertEqual(record["common_coordinates"], 1792)
        self.assertEqual(record["meets_on_prefix"], 22)
        self.assertTrue(record["finite_three_level_gate"])
        for k, v in prior["fields"].items():
            if k != "void":
                self.assertEqual(v, record["fields"][k])
        result = record["candidate"]
        self.assertEqual(result["reconstructed"], prior["candidate"]["reconstructed"])
        geo = record["fields"]["void"]["by_stage"]["geostatic"]
        self.assertTrue(geo["meets"])
        self.assertGreater(geo["cosine"], 0)
        self.assertLess(geo["cosine"], 0.1)
        self.assertGreater(geo["observed_order"], 0)
        self.assertLess(geo["fine_norm"], 1e-14)
        self.assertEqual(result["stored"], {k: geo[k] for k in result["stored"]})
        self.assertEqual(set(record["levels"]), set(map(str, LEVELS)))
        for n, row in record["levels"].items():
            ref = source["routes"]["original"]["levels"][n]
            self.assertTrue(row["complete"])
            self.assertIsNone(row["stop"])
            for key in (
                "input_sha256",
                "source_sha256",
                "attempts",
                "accepted",
                "dissipation_sha256",
            ):
                self.assertEqual(row[key], ref[key])
            for k, limit in source["independent_limits"].items():
                self.assertLessEqual(row["reassembly"]["maxima"][k], limit)
            changes = record["comparisons"][n]
            self.assertTrue(changes["schedule"]["same_decisions"])
            self.assertEqual(changes["schedule"]["changed_intervals"], 0)
            self.assertEqual(len(changes["fields"]), 22)
            self.assertEqual(
                [k for k, v in changes["fields"].items() if v["changed_components"]],
                ["void"],
            )
            self.assertLessEqual(result["levels"][n]["max_absolute"], np.spacing(0.7))

    def test_total_reference_is_isolated(self):
        from reference_volume import ANCHOR, SOURCE, inputs, reference

        inputs()
        self.assertEqual(SOURCE, "src/stages.rs")
        for newline in (b"\n", b"\r\n"):
            body = newline.join((b"first", ANCHOR, b"last"))
            after = reference(body)
            self.assertIn(ANCHOR + newline, after)
            self.assertTrue(after.endswith(newline + b"last"))
            self.assertIn(b"initial.void_ratio", after)
            self.assertIn(b"volume_strain.exp_m1()", after)
            self.assertIn(b"states[point]", after)
            with self.assertRaisesRegex(ValueError, "unknown material"):
                reference(after)
        for invalid in (b"", ANCHOR + ANCHOR):
            with self.assertRaisesRegex(ValueError, "unknown material"):
                reference(invalid)
