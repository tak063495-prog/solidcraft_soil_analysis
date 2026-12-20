"""Independently check compact guesses and the bounds of the joint correction."""

import json
import unittest
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import sweep
from predictors import encode

HERE = Path(__file__).resolve().parent


class Predictors(unittest.TestCase):
    def test_integer_roundoff(self):
        u = np.random.default_rng(67).standard_normal((4, 120))
        v, scale = encode(u)
        self.assertEqual(v.dtype, "<i2")
        delta = np.diff(u, axis=0, prepend=np.zeros_like(u[:1]))
        self.assertTrue(
            np.all(np.abs(delta - v * scale[:, None]) <= scale[:, None] / 2)
        )
        with self.assertRaises(ValueError):
            encode(np.zeros_like(u))

    def test_seed_schedule(self):
        src = HERE / "predictors.npz"
        self.assertEqual(
            sha256(src.read_bytes()).hexdigest(),
            "a3e138588bae0240ec8f155bceb715d3736238f43c8124dcdfbf0ef98da36242",
        )
        ref = json.loads((HERE / "paths.json").read_bytes())
        with np.load(src, allow_pickle=False) as z:
            self.assertEqual(set(z.files), {"levels", "pred", "scale"})
            self.assertEqual(z["pred"].dtype, "<i2")
            for k in ("guards62", "again"):
                np.testing.assert_array_equal(
                    z["levels"], [row[0] for row in ref["paths"][k]["history"]]
                )
        self.assertLess(ref["repeat"]["relative"], 0.00011)
        self.assertLess(ref["repeat"]["max_mm"], 0.0017)

    def test_joint_respects_step_cap_and_order(self):
        base = SimpleNamespace(load=0.90, hist=[np.zeros(1)])
        for q in (0.97, 1.0):
            with patch.object(
                sweep, "pinned", return_value=SimpleNamespace(load=q)
            ) as pin:
                result = sweep.adjust(
                    None,
                    base,
                    np.zeros((2, 1)),
                    np.array([0.94, 1.0]),
                    np.zeros((2, 1, 2)),
                    np.zeros(2),
                    18716,
                    lock=18615,
                )
                self.assertEqual(result, (None, 0))
                self.assertEqual(pin.call_args.args[-1], 18615)
