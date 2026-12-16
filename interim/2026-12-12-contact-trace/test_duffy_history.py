"""Protect the three distinct histories, their clocks and the unrounded criteria."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from check_duffy_history import project
from duffy_history import run
from duffy_history_report import (
    AREA,
    CELLS,
    FIRST,
    METRICS,
    OUT,
    SOURCE,
    STEPS,
    THRESHOLD,
    balanced,
    check_clock,
    compare_history,
    load,
    quantities,
    status,
    upper,
)
from duffy_shear_report import intervals, normalize
from radial_integrals import active
from slip_radial import COEFFICIENT_LIMIT, step


class ShearUnits(unittest.TestCase):
    def test_cone_padded_limit_and_rejection(self):
        # The full padded interval must fit strictly below the coefficient limit.
        high = COEFFICIENT_LIMIT - 11 - 1
        self.assertEqual(high + 11, COEFFICIENT_LIMIT - 1)
        self.assertLess(9 * (high + 11) ** 2, 2**63)
        f = np.full((1, 2, 3, 15), high, np.int64)
        self.assertFalse(active(f, 11).any())
        f[:, :, 2] = high // 2
        self.assertTrue(active(f, 11).all())
        f[:, :, 0] = high + 1
        with self.assertRaisesRegex(ValueError, "cone"):
            active(f, 11)
        with self.assertRaisesRegex(ValueError, "coefficients"):
            step(f, 11)

    def test_exact_limit_and_directed_rounding(self):
        values = [1, 1, 10**6, 10**6] * 2
        self.assertEqual(intervals(values), [[THRESHOLD, THRESHOLD]] * 2)
        self.assertEqual(status(THRESHOLD, THRESHOLD), "within")
        self.assertEqual(status(THRESHOLD, THRESHOLD + 1), "unknown")
        self.assertEqual(status(THRESHOLD + 1, THRESHOLD + 1), "exceeds")
        with self.assertRaisesRegex(ValueError, "squared"):
            intervals([1, 2, 0, 3] * 2)
        with self.assertRaisesRegex(ValueError, "undefined"):
            upper((1, 2, 3, 0))

    def test_mesh_normalization_is_invariant(self):
        for depth in (6, 7, 10):
            n = 2 * 4**depth
            # Uniform difference of 1 and reference of 1000, unit area.
            values = [
                n,
                n,
                n * 10**6,
                n * 10**6,
                n * n,
                n * n,
                n * n * 10**6,
                n * n * 10**6,
            ]
            _, b, c, _, _, f, g, _ = normalize(depth, values)
            self.assertEqual((b, c, f, g), quantities(n, n, 1000, 1000, n))
            self.assertEqual(upper((b, c, f, g)), [THRESHOLD] * 2)
            self.assertEqual(f, AREA**2)
        with self.assertRaisesRegex(ValueError, "area"):
            normalize(6, [1, 1, 1, 1, CELLS + 1, CELLS + 1, 1, 1])

    def test_opening_slip_survives_reclosure(self):
        p = np.array([[[0.0, 0.0, -1e-5]]])
        q = np.array([[[6e-5, 0.0, 1e-5]]])
        e = np.zeros((1, 1, 2))
        s = e.copy()
        project(p, q, e, s)
        np.testing.assert_allclose(s, [[(3e-5, 0)]], rtol=0, atol=1e-18)
        self.assertFalse(e.any())
        project(q, q - [[[0.0, 0.0, 2e-5]]], e, s)
        np.testing.assert_allclose(s, [[(3e-5, 0)]], rtol=0, atol=1e-18)

    def test_bad_steps_and_sums_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "clock"):
            check_clock([(0, 1)] * STEPS)
        for cells, error in (
            ("4,plus,2,0,0,0,0,0", "misaligned"),
            ("4,plus,1,0,0,1,0,0", "spatial"),
            ("4,plus,1,0,0,1,1,0", "sticking"),
        ):
            with self.assertRaisesRegex(ValueError, error):
                balanced(
                    iter([cells.split(",")]), 4, "plus", [(0, 0)], [(0, 0, 0, 0)], []
                )

    def test_inputs_are_bound_to_metadata(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / SOURCE.name
            path.write_bytes(SOURCE.read_bytes())
            path.with_suffix(".csv").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "archive"):
                compare_history(path)
            with self.assertRaisesRegex(ValueError, "output"):
                run(None, None, None, None, path, False)


class FullComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report, cls.series = compare_history()

    def test_exact_archive_and_scope(self):
        self.assertEqual(self.report, load(OUT))
        self.assertEqual(self.report["reference"], "d6")
        self.assertEqual(self.report["threshold_ppb"], 10**6)
        self.assertFalse(self.report["continuum_equilibrium_certified"])
        self.assertIsNone(self.report["absolute_error_upper"])
        self.assertEqual(self.report["zero_prefix"], 829)
        self.assertEqual(sum(self.report["stage_counts"]), 4156)

    def test_every_defined_step_and_observation(self):
        for side, rules in self.series.items():
            for key, rows in rules.items():
                info = self.report["sides"][side][key]
                groups = info["groups"]
                self.assertEqual([r[0] for r in rows], list(range(830, 4157)))
                self.assertEqual(groups["0"], {"steps": 512, "defined": 0})
                self.assertEqual(groups["anchors"]["defined"], 345)
                self.assertEqual(groups["1"]["defined"], 195)
                self.assertEqual(groups["5"]["defined"], 572)
                if key == "P8":
                    expected = (7, 7) if side == "plus" else (10, 8)
                else:
                    self.assertEqual(info["ambiguous_cells"], [[1047, 6]])
                    expected = (0, 0)
                for j, metric in enumerate(METRICS, 1):
                    labels = [status(*r[j]) for r in rows]
                    self.assertNotIn("unknown", labels)
                    self.assertEqual(labels.count("exceeds"), expected[j - 1])
                    self.assertEqual(
                        groups["all"][metric]["within"], labels.count("within")
                    )
                    self.assertEqual(groups["5"][metric]["within"], 572)

    def test_critical_steps_and_integrated_ratios(self):
        for side, rules in self.series.items():
            self.assertEqual(
                rules["d4"][830 - FIRST][1:], [[397452, 795366], [438912, 975227]]
            )
            self.assertEqual(rules["d5"][1047 - FIRST][1], [0, 245009])
            for key, expected in (("d4", [36378, 20189]), ("d5", [9376, 4517])):
                results = self.report["sides"][side][key]["groups"]["all"]
                self.assertEqual([results[k]["upper_ppb"] for k in METRICS], expected)
        self.assertEqual(self.series["minus"]["P8"][842 - FIRST][1], [1011428, 1042940])
