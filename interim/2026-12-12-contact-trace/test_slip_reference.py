"""Check reference envelopes, data bindings and histories across subdivisions."""

import unittest
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from slip_history import HASHES, ROOT, UNIT, U, load, write
from slip_reference import advance, floor, project
from slip_report import archive, read_rows


class ElasticTests(unittest.TestCase):
    def test_projection_covers_rectangle_and_radius(self):
        vals = list(product((-100, -2, 0, 2, 100), repeat=2))
        a, b = map(np.asarray, zip(*product(vals, repeat=2)))
        a, b = np.minimum(a, b), np.maximum(a, b)
        for r, s in ((0, 0), (0, 5), (1, 2), (17, 101), (120, 220)):
            low, high = project(a, b, np.full((len(a), 1), r), np.full((len(a), 1), s))
            self.assertTrue((low <= high).all())
            for weights in product((0, 0.25, 0.5, 0.9, 1), repeat=2):
                trial = a + np.array(weights) * (b - a)
                length = np.linalg.norm(trial, axis=1, keepdims=True)
                for radius in (r, (r + s) / 2, s):
                    actual = trial * np.minimum(1, radius / np.maximum(length, 1e-15))
                    self.assertTrue(
                        ((low <= actual + 1e-12) & (actual <= high + 1e-12)).all()
                    )
        with self.assertRaisesRegex(ValueError, "disk"):
            project(a, b, np.ones((len(a), 1)), np.zeros((len(a), 1)))

    def test_single_step_or_safe_whole_disk(self):
        old = np.zeros((4, 3, 15), dtype=np.int64)
        old[:, 2] = 10
        new = old.copy()
        new[:, 0] = 5
        new[1, 2] = -20
        new[2, 0] = 1 << 26
        old[3, 2] = -1
        zero = np.zeros((4, 2), dtype=np.int64)
        low, high = advance(old, new, zero, zero, 0)
        np.testing.assert_array_equal(high, [[5, 0], [0, 0], [15, 15], [15, 15]])
        np.testing.assert_array_equal(low, [[5, 0], [0, 0], [-15, -15], [-15, -15]])

    def test_signed_mean_scaling(self):
        a = np.array([[-U, 0], [U, 2 * U]])
        b = a + U
        self.assertEqual(
            floor([[-4 * UNIT, -3 * UNIT], [6 * UNIT, 7 * UNIT]], a, b), 5 * U
        )
        self.assertEqual(floor([[0, UNIT], [0, UNIT]], a, b), 0)
        with self.assertRaisesRegex(ValueError, "enclosure"):
            floor([[0, 0], [0, 0]], b, a)

    def test_corrupt_csv(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.json"
            path.with_suffix(".csv").write_bytes(b"changed")
            write({"csv": "unknown", "units_per_metre": U}, path, False)
            with self.assertRaisesRegex(ValueError, "step file"):
                read_rows(path, "columns")

    def test_history_archives(self):
        records = archive([6, 7, 8])
        for depth, (summary, series) in records.items():
            self.assertEqual(summary, load(ROOT / f"bounded-{depth}.json"))
            self.assertFalse(summary["continuum_equilibrium_certified"])
            self.assertIsNone(summary["absolute_error_upper"])
            for side in HASHES:
                data = summary["sides"][side]
                self.assertEqual(len(series[side]), 4156)
                self.assertEqual(data["all"]["steps"], 4156)
                self.assertEqual(data["anchors"]["steps"], 448)
                self.assertIsNone(data["stage_0"]["within_one_per_mille"])
                self.assertTrue(data["all"]["within_one_per_mille"])
                self.assertTrue(data["anchors"]["signed_within_one_per_mille"])
                self.assertTrue(data["all"]["steps_bounded"] < 4156 - 829)
                # Reconstruct numerators and denominators from the exported
                # columns. Verify the last ppb by squaring on either side.
                for key, group in data.items():
                    den = field = signed = count = 0
                    for line in series[side]:
                        _, stage, anchor, n, u, sq, total, lower, _ = map(
                            int, line.split(",")[1:]
                        )
                        if (
                            key != "all"
                            and key != f"stage_{stage}"
                            and not (key == "anchors" and anchor)
                        ):
                            continue
                        self.assertEqual(u, U)
                        field += sq * n
                        signed += total**2
                        den += (lower * n) ** 2
                        count += int(lower > 0 and 1000000 * sq <= n * lower**2)
                    self.assertEqual(count, group["steps_bounded"])
                    for prefix, value in (("", field), ("signed_", signed)):
                        ppb = group[prefix + "relative_upper_ppb"]
                        if den:
                            self.assertEqual(
                                group[prefix + "within_one_per_mille"],
                                value * 10**6 <= den,
                            )
                            self.assertLessEqual(value * 10**18, ppb**2 * den)
                            if ppb:
                                self.assertGreater(value * 10**18, (ppb - 1) ** 2 * den)
                        else:
                            self.assertIsNone(ppb)
                            self.assertIsNone(group[prefix + "within_one_per_mille"])
        self.assertFalse(
            records["7"][0]["sides"]["minus"]["stage_6"]["within_one_per_mille"]
        )
        for side in HASHES:
            for key, row in records["8"][0]["sides"][side].items():
                if key != "stage_0":
                    self.assertTrue(row["within_one_per_mille"])
                    self.assertTrue(row["signed_within_one_per_mille"])

    def test_published_stage_table(self):
        info = load(ROOT / "bounded-8.json")["sides"]
        text = (ROOT.parent / "SLIP_HISTORY.ja.md").read_text(encoding="utf8")
        for key in ["all", "anchors", *[f"stage_{k}" for k in range(7)]]:
            values = [f"{info['plus'][key]['steps']:,}"]
            for prefix in ("", "signed_"):
                for side in ("plus", "minus"):
                    value = info[side][key][prefix + "relative_upper_ppb"]
                    values.append("—" if value is None else f"{value / 1e7:.7f}%")
            self.assertIn("|" + "|".join(values) + "|", text)


if __name__ == "__main__":
    unittest.main()
