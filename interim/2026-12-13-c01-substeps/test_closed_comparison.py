"""Exercise signed interval contributions independently of the C-01 solver."""

import copy
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from closed_comparison import (
    BASE,
    CAPPED,
    GRID,
    REPORT,
    delta_parts,
    first_changed,
    paired_study,
    read,
    sha,
)
from stage_table import render


def synthetic(slip, anchor=0, free=0):
    # One contact, two intervals, two adjacent level pairs. Unit transfer.
    inc = np.zeros((3, 2, 1, 1))
    inc[0, :, 0, 0] = np.asarray(slip) * 1e-6
    inc[2, :, 0, 0] = 1e-6
    ref = np.zeros((2, 2, 1, 1))
    ref[0] = anchor * 1e-6
    residual = np.zeros((2, 2))
    residual[0] = free * 1e-6
    return {
        "inc": inc,
        "maps": np.ones((2, 1, 1)),
        "first": np.array([0]),
        "ref": ref,
        "residual": residual,
        "max_force_kn": 0.0,
        "force": (ref - np.diff(inc, axis=0)).sum(axis=(2, 3)) + residual,
    }


class StageTable(unittest.TestCase):
    def test_zero_and_discrete_rows(self):
        a = read(BASE)
        rows = list(csv.DictReader(io.StringIO(render(a, a).decode("utf-8-sig"))))
        self.assertEqual(len(rows), 176)
        self.assertEqual(len({(r["stage"], r["field"]) for r in rows}), 176)
        self.assertTrue(all(None not in r and None not in r.values() for r in rows))
        last = {r["field"]: r for r in rows if r["stage"] == "common"}
        self.assertEqual(last["reaction"]["field_ja"], "反力")
        self.assertEqual(float(last["reaction"]["fine_ratio_test_over_base"]), 1)
        self.assertEqual(last["pore"]["fine_ratio_test_over_base"], "")
        self.assertEqual(last["contact_status"]["test_fine_norm"], "")
        self.assertEqual(last["contact_status"]["base_coarse_mismatches"], "0")
        self.assertEqual(last["reaction"]["points"], "1792")

    def test_require_common_inputs_and_complete_verdict(self):
        a = read(BASE)
        changed = copy.deepcopy(a)
        changed["levels"]["512"]["input_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "inputs"):
            render(a, changed)
        changed = copy.deepcopy(a)
        changed["verdict"]["passed"] -= 1
        with self.assertRaisesRegex(ValueError, "coverage"):
            render(a, changed)


class RecordedStudy(unittest.TestCase):
    def test_different_route_or_build_cannot_reuse_original_report(self):
        trial = read(CAPPED)
        with self.assertRaisesRegex(ValueError, "different baseline"):
            paired_study(None, None, {**trial, "route": "alternate"})
        with self.assertRaisesRegex(ValueError, "unknown study route"):
            paired_study(None, None, {**trial, "route": "../opening-80"})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "build.json").write_text(
                json.dumps({**trial["build"], "proposal": "slip-weight-4"}),
                encoding="utf8",
            )
            with self.assertRaisesRegex(ValueError, "different study build"):
                paired_study(None, path, trial)

    def test_measured_weighted_proposal(self):
        path = CAPPED.with_name("weighted-step.json")
        trial = read(path)
        self.assertEqual(
            sha(path),
            "314ced278ca7088fe7931d8fe9016674660e7df6d8122d785e11209be71ca986",
        )
        self.assertEqual(trial["build"]["proposal"], "slip-weight-4")
        self.assertEqual(trial["verdict"]["passed"], 154)
        self.assertEqual(trial["meets_on_prefix"], 22)
        self.assertTrue(trial["verdict"]["all_passed"])
        self.assertEqual(
            path.with_suffix(".csv").read_bytes(), render(read(BASE), trial)
        )
        result = read(path.with_name("weighted-comparison.json"))
        self.assertEqual(result["capped_sha256"], sha(path))
        for k in ("coarse_norm", "fine_norm"):
            self.assertLess(
                result["capped"]["reaction"][k], result["original"]["reaction"][k]
            )
        for n, shorter in ((256, 33), (512, 17), (1024, 2)):
            layer = trial["levels"][str(n)]
            self.assertEqual(layer["changed_status_entries"], 0)
            self.assertEqual(layer["step_check"]["shorter_proposals"], shorter)
        carry = read(path.with_name("weighted-carry.json"))
        self.assertEqual(carry["trial_sha256"], sha(path))
        for name in ("reverse", "return"):
            self.assertGreater(carry["trial"][name]["cumulative_cosine"], 0.93)
        self.assertEqual(
            result["fine_norm_change"]["recontact"]["larger"], ["plastic_dissipation"]
        )

    def test_measured_gain_and_withheld_dissipation(self):
        data = read(CAPPED)
        comparison = read(REPORT)
        self.assertEqual(
            sha(CAPPED),
            "859122fa3f1310f9b1d76ce9d83e6effbb2e5978cc76d9253db35aa1501a13ae",
        )
        self.assertEqual(sha(CAPPED), comparison["capped_sha256"])
        self.assertEqual(sha(BASE), comparison["base_sha256"])
        self.assertEqual(
            CAPPED.with_suffix(".csv").read_bytes(), render(read(BASE), data)
        )
        self.assertEqual(data["meets_on_prefix"], 22)
        self.assertEqual(data["verdict"]["passed"], 152)
        self.assertEqual(
            data["verdict"]["exceptions"],
            {"plastic_dissipation": ["reverse", "return"]},
        )
        self.assertFalse(data["verdict"]["all_passed"])
        for n, width, count, first in [
            (256, 1 / 1024, 74, 243),
            (512, 1 / 2048, 138, 239),
            (1024, 1 / 4096, 276, 239),
        ]:
            row = data["levels"][str(n)]
            self.assertEqual(row["changed_status_entries"], 0)
            self.assertEqual(row["step_check"]["all_capped_trials"], count)
            self.assertEqual(row["step_check"]["maximum_after_full"], width)
            self.assertEqual(
                comparison["first_changed_grid"][str(n)]["reaction"], first
            )
        old = comparison["original"]["reaction"]
        new = comparison["capped"]["reaction"]
        self.assertGreater(new["coarse_norm"], old["coarse_norm"])
        self.assertLess(new["fine_norm"], old["fine_norm"])
        self.assertAlmostEqual(new["observed_order"], 0.953956813)

    def test_signed_force_balance(self):
        c = read(REPORT)
        effect = c["top_y_change"]
        self.assertEqual([r["grid"] for r in c["intervals"]], list(range(239, 257)))
        v = np.array([r["slip_mn2"] for r in c["intervals"]])
        np.testing.assert_allclose(v.sum(axis=0), effect["slip_mn2"], rtol=1e-13)
        for j, key in enumerate(["coarse_norm", "fine_norm"]):
            before = c["original"]["top_y"][key]
            after = c["capped"]["top_y"][key]
            self.assertAlmostEqual(
                effect["total_mn2"][j], (after**2 - before**2) * 1e12
            )
            self.assertLess(abs(effect["unexplained_mn2"][j]), effect["bound_mn2"][j])


class Attribution(unittest.TestCase):
    def test_future_weight_and_sign(self):
        start = synthetic([1, 1])
        end = synthetic([3, 2])
        parts, values = delta_parts(start, end)
        # 3² + 2² - 1² - 1² = +11 mN². The first slip change of 2
        # persists through both samples, the second change is -1.
        np.testing.assert_allclose(values[:, :, 0], [[14, -3], [0, 0]])
        np.testing.assert_allclose(parts["total_mn2"], [11, 0])
        np.testing.assert_allclose(parts["slip_mn2"], [11, 0])
        inverse, values2 = delta_parts(end, start)
        np.testing.assert_allclose(inverse["total_mn2"], [-11, 0])
        np.testing.assert_allclose(values2, -values)

    def test_include_anchor_and_free_terms(self):
        parts, values = delta_parts(
            synthetic([1, 1]), synthetic([1, 1], anchor=2, free=-1)
        )
        self.assertFalse(values.any())
        np.testing.assert_allclose(parts["anchor_mn2"], [12, 0])
        np.testing.assert_allclose(parts["free_mn2"], [-6, 0])
        np.testing.assert_allclose(parts["total_mn2"], [6, 0])
        self.assertLess(max(map(abs, parts["unexplained_mn2"])), 1e-12)

    def test_reject_inconsistent_transfer(self):
        for key in ["maps", "first", "force"]:
            a = synthetic([1, 1])
            b = synthetic([1, 1])
            b[key].flat[0] += 1
            with self.assertRaises(ValueError):
                delta_parts(a, b)

    def test_first_change_counts_from_previous_endpoint(self):
        start = np.zeros((GRID + 1, 3))
        self.assertIsNone(first_changed(start, start))
        end = start.copy()
        end[GRID, 2] = 1
        self.assertEqual(first_changed(start, end), GRID)
        end[0, 0] = 1
        self.assertEqual(first_changed(start, end), 0)
        with self.assertRaises(ValueError):
            first_changed(start[:-1], end[:-1])


if __name__ == "__main__":
    unittest.main()
