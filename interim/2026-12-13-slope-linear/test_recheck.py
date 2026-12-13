"""Regress the paired material-partition decisions independently of the solver."""

import gzip
import json
import unittest
from pathlib import Path

from recheck_audit import clean, compare, control


class RecheckTests(unittest.TestCase):
    folder = Path(__file__).with_name("recheck-evidence")

    def inputs(self, name):
        def raw(suffix):
            return gzip.decompress(
                (self.folder / (name + suffix + ".jsonl.gz")).read_bytes()
            )

        return control(name, raw("-base")), [
            json.loads(row) for row in raw("").splitlines()
        ]

    def test_matching_intervals(self):
        reports = json.loads((self.folder / "summary.json").read_bytes())
        build = json.loads((self.folder / "build.json").read_bytes())
        for name, gmres in (("late", 6869), ("span", 17869)):
            base, probe = self.inputs(name)
            report = compare(name, base, probe, build["binary"], probe[0]["settings"])
            self.assertEqual(
                report, {k: v for k, v in reports[name].items() if k != "fields"}
            )
            self.assertTrue(report["matched"])
            self.assertEqual(report["trial"]["gmres"], gmres)
            self.assertEqual(report["trial"]["accepted"], report["control"]["accepted"])
            self.assertEqual(report["trial"]["rejected"], 0)
            self.assertEqual(report["taken"], report["rechecked"])
        fields = reports["span"]["fields"]
        self.assertEqual(fields["last_return"]["mismatches"], 0)
        self.assertEqual(fields["points"], 129600)
        for field in (
            "displacement_m",
            "equivalent_plastic_strain",
            "effective_stress_compression_positive_kpa",
        ):
            self.assertLess(fields["fields"][field]["relative_norm"], 2e-7)

    def test_modified_decision_and_force(self):
        for mode in ("take", "force", "first", "deleted"):
            with self.subTest(mode=mode):
                base, probe = self.inputs("late")
                body = probe[1:-1]
                i = next(i for i, e in enumerate(body) if e["kind"] == "recheck")
                if mode == "take":
                    body[i]["take"] = False
                elif mode == "force":
                    body[i + 1]["relative_force_residual"] = 0
                elif mode == "first":
                    body[i - 1]["linear_solve"]["iterations"] += 1
                else:
                    del body[i]
                with self.assertRaises(ValueError):
                    clean(body, base)

    def test_retain_if_refreshed_residual_is_already_small(self):
        base, probe = self.inputs("late")
        body = probe[1:-1]
        i = next(i for i, e in enumerate(body) if e["kind"] == "recheck")
        body[i].update(refreshed=1e-9, trial=1e-12)
        body[i + 1].update(relative_force_residual=1e-12)
        with self.assertRaisesRegex(ValueError, "decision"):
            clean(body, base)
        body[i]["take"] = False
        body[i + 1].update(
            reason="material_repartition_retain", relative_force_residual=1e-9
        )
        self.assertFalse(clean(body[: i + 2], base)[1][0]["take"])
