import json
import unittest
from copy import deepcopy
from fractions import Fraction

import numpy as np
from directional import run
from local_history import HERE, reference, verify
from pair_distance import classify, compare, spans, squared_distance


class LocalHistory(unittest.TestCase):
    def test_support_gates_never_restart(self):
        for name, last, stop, inside, unresolved in (
            ("minus", 848, 850, [850], []),
            ("plus-860", 851, 860, [856], [857]),
        ):
            base, _ = reference(name)
            entry = json.loads((HERE / f"{name}-local.json").read_bytes())
            rows = verify(entry)
            self.assertEqual(rows[: len(base["rows"])], base["rows"])
            self.assertEqual(rows[-1]["step"], stop)
            self.assertEqual(entry["consecutive"], last)
            self.assertEqual(entry["summary"]["inside_steps"], inside)
            self.assertEqual(entry["summary"]["unresolved_steps"], unresolved)
            self.assertFalse(entry["passed"])
            self.assertIsNone(entry["full_history_relative_upper"])

    def test_reject_skip_or_lost_history(self):
        entry = json.loads((HERE / "plus-860-local.json").read_bytes())
        for key, value in (
            ("step", 854),
            ("history", 0.0),
            ("domain_m", 1.0),
            ("lower_nm", 0.0),
            ("support", 0.0),
            ("small_gain", 1.0),
        ):
            other = deepcopy(entry)
            other["new_rows"][0][key] = value
            with self.subTest(key=key), self.assertRaises(AssertionError):
                verify(other)
        for key, value in (
            ("consecutive", 856),
            ("passed", True),
            ("full_history_relative_upper", 0.0),
            ("new_tail", entry["new_tail"][:-1]),
            ("reference_sha256", "wrong"),
        ):
            with self.subTest(key=key), self.assertRaises(AssertionError):
                verify({**entry, key: value})

    def test_requires_force_space(self):
        with self.assertRaisesRegex(ValueError, "force-space"):
            run(None, None, follow_local=True)


class PairDistance(unittest.TestCase):
    def test_dyadic_matches_rationals(self):
        rng = np.random.default_rng(2814)
        for _ in range(12):
            x, y = rng.normal(size=(2, 30)) * np.exp2(
                rng.integers(-60, 10, size=(2, 30))
            )
            x[:2] = y[:2]
            exact = sum(
                (Fraction(float(a)) - Fraction(float(b))) ** 2
                for a, b in zip(x, y, strict=True)
            )
            self.assertEqual(Fraction(*squared_distance(x, y)), exact)
        self.assertEqual(squared_distance([0.0], [-0.0]), (0, 1))
        self.assertFalse(classify([np.nextafter(2e-8, 0)], [0.0])[0])
        self.assertTrue(classify([np.nextafter(2e-8, np.inf)], [0.0])[0])
        self.assertEqual(spans([1, 2, 4, 5, 7]), [[1, 2], [4, 5], [7, 7]])

    def test_paired_series(self):
        record = json.loads((HERE / "paired-radius.json").read_bytes())
        self.assertEqual(compare(), record)
        self.assertEqual(record["disjoint"], 323)
        self.assertEqual(record["phases"][1]["disjoint_ranges"][0], [864, 865])
        self.assertEqual(record["phases"][3]["peak_step"], 2004)
        self.assertFalse(record["passed"])
