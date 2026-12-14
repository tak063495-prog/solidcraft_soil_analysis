"""Reproduce all-increment comparisons without the large solver blocks."""

import csv
import unittest

import numpy as np
from probe_history import COUNT, HEADER, HERE, NAMES, digest, load, onset, ranges


class ProbeHistoryTests(unittest.TestCase):
    def test_onset_handles_missing_sliding(self):
        self.assertEqual(onset(np.array([[1, 2, 0], [0, 2, 2]])), [None, 1, 2])
        for bad in (np.empty((0, 3)), np.array([[3]])):
            with self.assertRaisesRegex(ValueError, "status"):
                onset(bad)

    def test_archive(self):
        report = load(HERE / "probe-history.json")
        self.assertEqual(report["observations"], digest(HERE / "common-probes.json"))
        self.assertEqual(report["limit"], 0.001)
        path = HERE / "probe-history.csv"
        self.assertEqual(report["csv_sha256"], digest(path))
        with path.open(encoding="utf8", newline="") as stream:
            reader = csv.DictReader(stream)
            self.assertEqual(tuple(reader.fieldnames), HEADER)
            rows = list(reader)
        self.assertEqual(len(rows), 2 * COUNT)
        for side, info in report["sides"].items():
            selected = [r for r in rows if r["side"] == side]
            self.assertEqual(
                [int(r["increment"]) for r in selected], list(range(1, COUNT + 1))
            )
            observed = [r["observed"] == "1" for r in selected]
            self.assertEqual(sum(observed), 448)
            self.assertEqual(len(info["probes"]), 72)
            self.assertEqual(info["trajectories"]["within"], 72)
            self.assertEqual(info["different_states"], 5 if side == "plus" else 6)
            counts = np.zeros((COUNT, 72), dtype=int)
            for change in info["switches"]:
                index = change["increment"] - 1
                self.assertFalse(observed[index])
                self.assertEqual({change["p8"], change["d6"]}, {1, 2})
                counts[index, change["point"]] += 1
            np.testing.assert_array_equal(
                counts.sum(axis=1), [int(r["different_states"]) for r in selected]
            )
            np.testing.assert_array_equal(
                counts.sum(axis=0), [p["different_states"] for p in info["probes"]]
            )
            self.assertEqual(info["probes"][58]["first_sliding"], [909, 910])
            for key, suffix, zeros in (("slip", "m", 838), ("integral", "m3", 829)):
                a, b = (
                    np.array([float(r[f"{key}_{field}_{suffix}"]) for r in selected])
                    for field in ("difference", "reference")
                )
                self.assertEqual(np.flatnonzero(b)[0], zeros)
                self.assertEqual(info[key]["all"]["counts"]["both_zero"], zeros)
                windows = [
                    (slice(None), info[key]["all"]),
                    (observed, info[key]["observed"]),
                ]
                windows += [
                    ([r["stage"] == s for r in selected], info[key]["stages"][s])
                    for s in NAMES
                ]
                for mask, reference in windows:
                    self.assertEqual(
                        ranges(a[mask], b[mask], report["limit"]), reference["counts"]
                    )
                    self.assertAlmostEqual(
                        float(np.linalg.norm(a[mask])),
                        reference["numerator"],
                        places=13,
                    )
                    self.assertAlmostEqual(
                        float(np.linalg.norm(b[mask])),
                        reference["denominator"],
                        places=13,
                    )
            self.assertLess(
                max(max(errors) for errors in info["replay_max_m"].values()), 1e-13
            )
