import math
import tempfile
import unittest
from pathlib import Path

import numpy as np
from dissipation_origin import (
    GRID,
    HERE,
    NAME,
    POINTS,
    STAGES,
    decompose,
    grid,
    read,
    sha,
)


class DissipationTests(unittest.TestCase):
    def test_recorded_history(self):
        d = read(HERE / "dissipation-origin.json")
        for name in ("current.json", "reference-volume.json"):
            source = read(HERE / name)
            if name == "current.json":
                source = source["routes"]["original"]
            self.assertEqual(
                source["fields"][NAME]["by_stage"]["return"],
                {"points": GRID, **d["cumulative"]},
            )
            self.assertEqual(
                {n: v["dissipation_sha256"] for n, v in source["levels"].items()},
                d["sha256"],
            )
        self.assertEqual(len(d["by_point"]), 32)
        self.assertEqual(list(d["by_stage"]), list(STAGES))
        self.assertFalse(d["cumulative"]["meets"])
        self.assertLess(d["entry"]["cosine"], -0.86)
        self.assertGreater(d["within_return"]["cosine"], 0.99)
        self.assertGreater(d["by_stage"]["reload"]["end_increment"]["cosine"], 0.99)
        self.assertLess(d["terms"]["entry_entry"], d["dot"])
        self.assertGreater(d["terms"]["local_local"], 0)
        for terms in (
            d["terms"].values(),
            d["by_point"],
            *[
                [r[k] for r in d["by_stage"].values()]
                for k in ("coarse_projection", "fine_projection")
            ],
        ):
            self.assertAlmostEqual(math.fsum(terms), d["dot"], delta=1e-20)

    def test_independent_terms(self):
        a = np.zeros((3, GRID * len(STAGES), POINTS))
        a[:, GRID:, 0] = np.array([0, 3, 2])[:, None]
        a[:, -GRID:, 0] += np.array([0, 2, 3])[:, None]
        d = decompose(a)
        self.assertEqual(
            d["terms"],
            {
                "entry_entry": -3 * GRID,
                "entry_local": 3 * GRID,
                "local_entry": -2 * GRID,
                "local_local": 2 * GRID,
            },
        )
        self.assertEqual(d["dot"], 0)
        for bad in (a[:, :-1], a[:, ::-1], a[1:]):
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                decompose(bad)

    def test_invalid_history(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "data"
            f.write_bytes(b"[0,1,[]]\n")
            with self.assertRaisesRegex(ValueError, "wrong dissipation"):
                grid(f, {"dissipation_sha256": "bad"})
            with self.assertRaisesRegex(ValueError, "invalid cumulative"):
                grid(f, {"dissipation_sha256": sha(f)})
