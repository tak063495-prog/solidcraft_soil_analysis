import copy
import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from batch import (
    HERE,
    LEVELS,
    ORDER,
    PC,
    PINNED,
    PLASTIC,
    STRESS,
    check,
    inputs,
    save,
    scaled,
    validate,
)
from study import compare, payload
from tangents import FACTORS, WIDTHS, assess, difference, perturbed, receive, retry


def stored(name):
    return json.loads((HERE / name).read_bytes())


def example():
    s = {STRESS: [1, 1, 1, 0, 0, 0], PLASTIC: [0] * 6, PC: 2, "void_ratio": 1}
    item = {
        "id": "test",
        "point": 351,
        "count": 1,
        "law": {"critical_state_m": 1.4},
        "strain": [0.0] * 6,
        "state": s,
    }
    out = {
        "event": "end",
        "error": None,
        "index": 0,
        "update": {"state": copy.deepcopy(s), "substeps": 1, "plastic_substeps": 0},
        ORDER: [1.0] * 36,
    }
    return item, out


class Partitions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calls = inputs()
        cls.study = stored("comparison.json")
        cls.fd = stored("tangent-check.json")

    def test_request_digests_and_failures(self):
        manifest = self.study["manifest"]
        self.assertEqual(manifest["levels"]["1"]["outputs"], PINNED)
        self.assertEqual(self.study["manifest_sha256"], self.fd["manifest_sha256"])
        for f in LEVELS:
            got = manifest["levels"][str(f)]
            self.assertEqual(
                got["inputs"],
                hashlib.sha256(payload(scaled(self.calls, f))).hexdigest(),
            )
            self.assertEqual(got["errors"], 112 if f == 1 else 0)
        failures = [item["id"] for item, reason in self.calls if reason is not None]
        self.assertEqual(
            self.fd["retry"], {"requests": 848, "retried": failures, "errors": 0}
        )
        self.assertEqual(len(set(failures)), 112)

    def test_successful_and_failed_groups(self):
        self.assertEqual(self.study["reference"], 64)
        for key, counts in (
            ("originally_stopped", {"351": 106, "272": 6}),
            ("originally_completed", {"351": 318, "272": 418}),
        ):
            data = self.study[key]
            self.assertEqual(data["inputs_by_point"], counts)
            self.assertEqual(data["complete"], sum(counts.values()))
            for field in ("stress", "pc", "tangent"):
                self.assertEqual(data["strict_decrease"][field], data["complete"])
                changes = [
                    v[field]["value"] for f, v in data["levels"].items() if f != "64"
                ]
                self.assertTrue(all(0 < y < x for x, y in itertools.pairwise(changes)))
            for row in data["levels"].values():
                self.assertEqual(row["failed"], {})
                self.assertEqual(row["successful_by_point"], counts)
                self.assertLessEqual(row["max_yield"]["value"], 1e-8)
                self.assertLessEqual(row["max_volume_error"]["value"], 1e-12)
        self.assertAlmostEqual(
            self.study["originally_stopped"]["levels"]["2"]["tangent"]["value"],
            0.03692970873,
        )
        self.assertAlmostEqual(
            self.study["originally_completed"]["levels"]["1"]["tangent"]["value"],
            0.35187594126,
        )

    def test_differences_keep_original_width_failures(self):
        self.assertEqual(len(self.fd["digests"]), 9)
        for f in FACTORS:
            items = scaled([(item, e) for item, e in self.calls if e], f)
            rows = self.fd["central_difference"][str(f)]
            for h, row in zip(WIDTHS, rows, strict=True):
                self.assertEqual(row["width"], h)
                self.assertEqual(row["evaluated"], 112)
                self.assertEqual(row["failed"], {})
                self.assertEqual(row["plastic_count_changes"], [])
                self.assertEqual(row["both"], 0 if h == 2e-7 else 112)
                self.assertEqual(row["element_passes"], 15 if h == 2e-7 else 112)
                self.assertEqual(
                    row["unmet_ids"], self.fd["retry"]["retried"] if h == 2e-7 else []
                )
                digest = hashlib.sha256(payload(list(perturbed(items, h)))).hexdigest()
                self.assertEqual(digest, self.fd["digests"][f"{f}-{h}"]["inputs"])

    def test_count_scaling_preserves_parent(self):
        before = copy.deepcopy(self.calls)
        trial = scaled(self.calls, 2)
        list(perturbed(trial, 2e-7))
        self.assertEqual(self.calls, before)
        with self.assertRaisesRegex(ValueError, "unplanned"):
            scaled(self.calls, 3)

    def test_missing_reordered_and_incomplete_end_rows(self):
        item, row = example()
        self.assertEqual(check([item], payload([row])), [row])
        for data in (
            b"",
            payload([row])[:-1],
            payload([dict(row, index=2)]),
            payload([row, row]),
        ):
            with self.assertRaises(ValueError):
                check([item], data)

    def test_bad_state_and_tangent(self):
        item, row = example()
        for key, value in (
            (STRESS, [-1] * 6),
            (STRESS, [1] * 6),
            (PC, -1),
            ("void_ratio", 1.1),
            (PLASTIC, [0] * 5),
        ):
            bad = copy.deepcopy(row)
            bad["update"]["state"][key] = value
            with self.assertRaises(ValueError):
                validate(item, bad)
        for bad in ([0] * 35, [float("nan")] * 36):
            with self.assertRaises(ValueError):
                validate(item, {**row, ORDER: bad})
        with self.assertRaisesRegex(ValueError, "invalid failure"):
            validate(item, dict(row, error="failed"))

    def test_failure_retained_outside_common_set(self):
        item, row = example()
        bad = {"error": "failed"}
        summary = compare([(item, None)], {1: [row], 2: [bad]}, [0], (1, 2))
        self.assertEqual(summary["complete"], 0)
        self.assertEqual(summary["levels"]["2"]["failed"], {"test": "failed"})
        self.assertIsNone(summary["levels"]["1"]["stress"])

    def test_tangent_columns_not_rows(self):
        d = np.arange(36).reshape(6, 6)
        stress = np.stack([d, -d], axis=1)
        self.assertEqual(difference(stress, d.ravel(), 1), (0, 0))
        self.assertGreater(difference(stress, d.T.ravel(), 1)[1], 0)
        with self.assertRaisesRegex(ValueError, "invalid central"):
            difference(stress * 0, d.ravel(), 1)

    def test_endpoint_missing_is_not_a_pass(self):
        item, row = example()
        cases = list(perturbed([item], 2e-7))
        ends = [
            copy.deepcopy({k: v for k, v in row.items() if k != ORDER}) for _ in cases
        ]
        for case, end in zip(cases, ends, strict=True):
            end["update"]["state"]["void_ratio"] = (
                2 * np.exp(-sum(case["strain"][:3])) - 1
            )
        ends[1] = {"error": "stopped"}
        got = assess([(item, None)], [0], [row], cases, ends, 2e-7)
        self.assertEqual(got["failed"], {"test/0/-1": "stopped"})
        self.assertEqual(got["unmet_ids"], ["test"])
        self.assertEqual(got["evaluated"], 0)

    def test_retry_must_preserve_success(self):
        item, row = example()
        with self.assertRaisesRegex(ValueError, "unexpected retry"):
            retry([(item, None)], {1: [row]}, [dict(row, attempts=[])])
        with self.assertRaisesRegex(ValueError, "different update"):
            retry(
                [(item, None)],
                {1: [row]},
                [dict(row, error="bad", attempts=[{"count": 1, "error": None}])],
            )

    def test_wrong_id_and_overwrite(self):
        item, row = example()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "trial.jsonl"
            path.write_bytes(payload([dict(row, point=351, id="wrong")]))
            with self.assertRaisesRegex(ValueError, "different probe"):
                receive(path, [item], "--primal", None)
            with self.assertRaises(FileExistsError):
                save(path, row)
