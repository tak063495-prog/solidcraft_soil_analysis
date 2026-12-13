import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from force_history import (
    GRID,
    HISTORY,
    PAGE,
    RESULT,
    interval_trials,
    read,
    render,
    split_slip,
)


class SlipTime(unittest.TestCase):
    def test_future_weights_match_one_increment_at_a_time(self):
        rng = np.random.default_rng(123)
        maps = rng.normal(size=(9, 4, 2))
        y = rng.normal(size=(2, 9))
        step = rng.normal(size=(3, 9, 4, 2))
        inc = np.cumsum(step, axis=1)
        resolved = split_slip(maps, y, inc)
        direct = np.zeros_like(resolved)
        for level in (0, 1):
            for k in range(9):
                for q in range(4):
                    delta = step[level, k, q] - step[level + 1, k, q]
                    direct[level, k, q] = sum(
                        y[level, j] * (maps[j, q] @ delta) for j in range(k, 9)
                    )
        np.testing.assert_allclose(resolved, direct, rtol=1e-12, atol=1e-13)
        inc[0, 2, 1, 1] = np.nan
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            split_slip(maps, y, inc)

    def test_exact_trial_bins(self):
        with tempfile.TemporaryDirectory() as d:
            file = Path(d) / "trace.jsonl"
            accepted = [
                {
                    "stage": "recontact",
                    "from": i / GRID,
                    "to": (i + 1) / GRID,
                    "accepted": True,
                }
                for i in range(GRID)
            ]
            reject = accepted[0] | {"accepted": False, "rolled_back": True}

            def write(rows):
                file.write_text(
                    "".join(json.dumps(r) + "\n" for r in rows), encoding="utf8"
                )

            write([reject, *accepted])
            counts = interval_trials(file)
            self.assertEqual(counts[0].tolist(), [1, 1])
            self.assertEqual(counts.sum(axis=0).tolist(), [GRID, 1])
            for bad in (
                accepted[:-1],
                accepted[1:],
                [accepted[0] | {"to": 2 / GRID}, *accepted[2:]],
                [reject | {"rolled_back": False}, *accepted],
            ):
                write(bad)
                with self.assertRaises(ValueError):
                    interval_trials(file)

    def test_stored_intervals(self):
        self.assertEqual(PAGE.read_bytes(), render().encode())
        data = read(HISTORY)
        prior = read(RESULT)["routes"]
        for name, peak, margin in (
            ("opening-80", 236, 9.856255),
            ("opening-90", 239, 2.869974),
            ("original", 241, -1.406551),
        ):
            h = data["routes"][name]
            first = h["first_grid"]
            self.assertEqual(
                [row["grid"] for row in h["rows"]], list(range(first, 257))
            )
            matrix = np.asarray([row["slip_mn2"] for row in h["rows"]])
            delta = matrix[:, 0] - matrix[:, 1]
            self.assertEqual(int(np.argmax(abs(delta.sum(axis=1)))) + first, peak)
            self.assertAlmostEqual(float(delta.sum()), margin, places=5)
            totals = (
                np.array([p["slip"]["dot_kn2"] for p in prior[name]["points"]]) * 1e12
            )
            np.testing.assert_allclose(
                matrix.sum(axis=0).T, totals, rtol=1e-10, atol=1e-11
            )
            for j, i in enumerate(h["first"]):
                self.assertFalse(matrix[: i - first, :, j].any())
        original = data["routes"]["original"]
        self.assertEqual(original["rows"][5]["attempts"], [[5, 0], [4, 0], [8, 0]])
        self.assertFalse(any(p[1] for r in original["rows"][4:] for p in r["attempts"]))


if __name__ == "__main__":
    unittest.main()
