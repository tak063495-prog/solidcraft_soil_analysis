"""Exercise signed interval contributions independently of the C-01 solver."""

import copy
import csv
import io
import unittest

import numpy as np
from closed_comparison import BASE, GRID, delta_parts, first_changed, read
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
