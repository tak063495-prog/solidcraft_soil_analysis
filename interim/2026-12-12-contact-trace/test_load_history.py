"""Cross-check archived C-02 force vectors against both pressure envelopes."""

import json
import unittest

import numpy as np
from normal_load import distance
from normal_load_history import HERE, SHAPE_NORM, TARGET, enclosure
from opening_history import HASHES, digest
from pressure_band import read_rows


def read(name):
    return json.loads((HERE / name).read_bytes())


class HistoryTests(unittest.TestCase):
    def test_saved_steps_nodes_and_reference_bounds(self):
        report = read("normal-load.json")
        old = read("normal-load-whole.json")
        values = read("normal-load-values.json")
        self.assertEqual(report["envelope_sha256"], digest(HERE / "pressure-band.csv"))
        rows = read_rows("normal-load.csv")
        self.assertEqual(len(rows), 364)
        prior = {(v["side"], int(v["step"])): v for v in read_rows("pressure-band.csv")}
        for side, hashes in HASHES.items():
            r = report["sides"][side]
            self.assertEqual(tuple(r["hashes"].values()), hashes)
            self.assertEqual((r["closed"], r["open"], r["partial"]), (2929, 1045, 182))
            self.assertEqual(sum(r["selected_depths"].values()), 4156)
            self.assertLessEqual(r["adaptive_max_defined"], TARGET)
            self.assertEqual(r["adaptive_unresolved"], [])
            self.assertEqual(
                old["sides"][side]["adaptive_unresolved"], [2003, 3613, 3706, 3707]
            )
            self.assertEqual(r["q6_outside_target_partial"], 176)
            subset = [x for x in rows if x["side"] == side]
            self.assertEqual(
                [int(t["step"]) for t in subset],
                sorted(n for s, n in prior if s == side),
            )
            self.assertEqual(len(r["nodes"]), 25)
            for item, (n, loads, probes) in zip(subset, values[side], strict=True):
                self.assertEqual(n, int(item["step"]))
                f, q = np.array(loads), np.array(probes)
                eps = float(item["radius_kn"])
                enclosure(f, eps / SHAPE_NORM, np.array(r["xy_m"]), prior[side, n])
                self.assertLessEqual(float(item["adaptive_relative_bound"]), TARGET)
                self.assertEqual(
                    r["nodes"][int(np.argmax(abs(q - f)))], int(item["node"])
                )
                for actual, name in zip(
                    distance(f, q, eps),
                    ("error_min_kn", "error_max_kn", "relative_min", "relative_max"),
                    strict=True,
                ):
                    self.assertAlmostEqual(actual, float(item[name]), places=12)
