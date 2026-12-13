import copy
import gzip
import json
import unittest

import numpy as np
from compare import load
from experiment import HERE
from force_chain_report import MATCH, ORDER, inspect
from force_gravity import PARENT
from force_native_audit import RUNS, validate
from force_native_session import decode
from late_linear import DIM


def read(path):
    return [json.loads(x) for x in gzip.decompress(path.read_bytes()).splitlines()]


class NativeTests(unittest.TestCase):
    def test_native_archives(self):
        result = load(MATCH / "summary.json")
        self.assertFalse(result["full_gravity"])
        self.assertEqual(result["committed"], PARENT)
        for key, divisors in RUNS.items():
            log = read(MATCH / (key + ".jsonl.gz"))
            build = {"binary": log[0]["binary"]}
            points = {
                d: gzip.decompress((MATCH / f"point-{d}.bin.gz").read_bytes())
                for d in divisors
            }
            info = validate(log, build, points, divisors)
            for d in divisors:
                self.assertEqual(info[str(d)], result["points"][str(d)])
                self.assertEqual(info[str(d)]["trial_zero"], d >= 112)
            for kind, field, value in (
                ("newton", "newton_iteration", 1),
                ("line", "after", 2.0),
                ("comparison", "partition_difference", 1.0),
                ("axis", "u", "fake"),
                ("response", "data", "broken"),
            ):
                bad = copy.deepcopy(log)
                next(x for x in bad if x["kind"] == kind)[field] = value
                with self.assertRaises(ValueError):
                    validate(bad, build, points, divisors)
            points[divisors[0]] = bytes(DIM * 8)
            with self.assertRaisesRegex(ValueError, "saved point"):
                validate(log, build, points, divisors)

    def test_material_history(self):
        folder = HERE / "native-check"
        log = read(folder / "replay.jsonl.gz")
        reference = load(folder / "summary.json")
        ratios = {
            d: load(MATCH / "summary.json")["points"][str(d)]["native"] for d in ORDER
        }
        build = {"binary": log[0]["binary"]}
        out = inspect(log, build, ratios)
        for k in ("sequential", "independent"):
            self.assertEqual(out[k], reference[k])
        self.assertEqual(len(out["sequential"]), 3)
        self.assertEqual(len(out["independent"]), 5)
        self.assertTrue(out["independent"][2]["local_checks"])
        self.assertIsNone(out["sequential"][2]["local_checks"])
        for field, value in (("from", PARENT), ("corrected", 1e-13), ("strain", 0)):
            bad = copy.deepcopy(log)
            next(r for r in bad if r.get("chain") and r.get("divisor") == 112)[
                field
            ] = value
            with self.assertRaises(ValueError):
                inspect(bad, build, ratios)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            inspect(log, build, dict.fromkeys(ORDER, 0))

    def test_response_mismatch(self):
        raw = np.zeros(DIM, dtype="<f8")
        raw[0] = 1e-9
        row = {
            "kind": "response",
            "mode": 5,
            "gravity": 0.993165,
            "id": 3,
            "scale_kn": 1e2,
            "required": 129600,
            "required_max": 1,
            "used": 129600,
            "force": 1e-11,
            "trial_zero": 1e-11,
        }
        _, v = decode(row, raw.tobytes(), 5, 0.993165, 3)
        np.testing.assert_array_equal(v, raw)
        for field, value in (
            ("force", 4.0),
            ("id", 4),
            ("mode", 2),
            ("trial_zero", None),
            ("used", 135855),
        ):
            with self.assertRaises(ValueError):
                decode(row | {field: value}, raw.tobytes(), 5, 0.993165, 3)
        with self.assertRaisesRegex(ValueError, "truncated"):
            decode(row, b"", 5, 0.993165, 3)


if __name__ == "__main__":
    unittest.main()
