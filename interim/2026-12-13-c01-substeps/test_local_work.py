"""Protect the private observation build, point balances and accepted-prefix comparison."""

import io
import json
import math
import unittest

import numpy as np
from local_work import KEYS, config, sources
from local_work_audit import GRID, POINTS, decomposition, history
from local_work_view import HERE, render, sha, summarize


class Samples:
    def __init__(self, slip, work):
        self.samples = {"accumulated": slip, "plastic_dissipation": work}

    def grid(self, name, n):
        return self.samples[name]


def small_history(change=None):
    trial, reference = io.BytesIO(), io.BytesIO()
    slip = np.zeros((4 * GRID, POINTS))
    work = slip.copy()
    for stage in range(4):
        for step in range(1, GRID + 1):
            t = step / GRID
            value = 1.0 if stage == 3 else 0.0
            index = stage * GRID + step - 1
            slip[index] = work[index] = value
            channels = [value, 0.0, 0.0, 0.0, 0.0, value, value, value]
            if change and stage == 3 and step == 2:
                channels[change[0]] = change[1]
            trial.write(
                json.dumps([stage, t, [[value, channels]] * POINTS]).encode() + b"\n"
            )
            reference.write(json.dumps([stage, t, [value] * POINTS]).encode() + b"\n")
    reference.write(b"[4,0.1,[]]\n")
    trial.seek(0)
    reference.seek(0)
    return trial, reference, Samples(slip, work), len(work)


class LocalWork(unittest.TestCase):
    def test_saved_measurements(self):
        report = HERE / "local-work.json"
        data = json.loads(report.read_bytes())
        raw = (HERE / "local-work.html").read_bytes()
        view = json.loads(raw.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(render(view), raw)
        self.assertEqual(view["report_sha256"], sha(report))
        self.assertEqual(view["start"], 234)
        self.assertEqual(set(view["levels"]), {"256", "512", "1024"})
        for n, series in view["levels"].items():
            self.assertEqual(len(series), 23)
            for frame in series:
                self.assertEqual(len(frame), 32)
                for w, p, m, r, l, b, a in frame:
                    self.assertTrue(
                        math.isclose(
                            w, math.fsum([p, m, r]), rel_tol=1e-12, abs_tol=1e-14
                        )
                    )
                    self.assertTrue(math.isfinite(l) and min(a, b) >= 0)
                    if n == "1024":
                        self.assertEqual((w, p, m, r, l, a - b), (0, 0, 0, 0, 0, 0))
        self.assertAlmostEqual(view["levels"]["512"][1][11][0], -43.82645, places=5)
        for key, pair in data["pairs"].items():
            self.assertEqual(
                view["comparisons"][key]["total"], pair["squared_change"] * 1e12
            )
            self.assertGreater(pair["terms"][1] / pair["squared_change"], 0.9998)
            for rows in (
                pair["by_point"],
                pair["by_level"],
                [v["terms"] for v in pair["by_interval"]],
            ):
                self.assertTrue(
                    math.isclose(
                        math.fsum(sum(r) for r in rows),
                        pair["squared_change"],
                        rel_tol=1e-12,
                    )
                )

    def test_isolated_observer(self):
        files = sources()
        code = files["src/joint_law.rs"]
        self.assertIn(b"#[serde(skip)]\n    pub local_work:", code)
        self.assertIn(b"fn stop_requested", files["examples/c01_methods.rs"])
        for n in (256, 512, 1024):
            plain = config(n, True)
            changed = config(n, False)
            rules = changed["settings"]["boundary_refinements"]
            self.assertTrue(rules["recontact"].pop("weight_closed_slip"))
            self.assertEqual(plain, changed)
            self.assertEqual(len(plain["stages"]), 3)
            self.assertNotIn("reload", rules)

    def test_channels_survive_acceptance_only(self):
        values, peak = history(*small_history())
        self.assertEqual(peak, 0)
        self.assertEqual(values.shape, (4 * GRID, POINTS, len(KEYS)))
        with self.assertRaisesRegex(ValueError, "inactive"):
            history(*small_history((0, 2.0)))
        with self.assertRaisesRegex(ValueError, "local work trace"):
            history(*small_history((6, 2.0)))
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            self.bad_work()

    def bad_work(self):
        a, b, grid, n = small_history()
        first = a.getvalue().replace(b"[1.0, 0.0, 0.0,", b"[2.0, 0.0, 0.0,", 1)
        history(io.BytesIO(first), b, grid, n)

    def test_interval_signs(self):
        values = np.zeros((2, 2, 3, 1, len(KEYS)))
        values[0, 0, 1:, 0, 0] = [1, 2]
        values[1, 0, 1:, 0, 0] = [1, 2]
        values[1, 0, 1:, 0, 1] = [2, 2]
        values[1, 1, 2, 0, 3] = 1
        values[..., 6] = values[..., :5].sum(axis=-1)
        row = decomposition(values)
        self.assertEqual(row["terms"], [0, 18, 0, -5, 0, 0])
        self.assertEqual(row["squared_change"], 13)
        self.assertEqual(row["by_interval"][0]["terms"][1], 18)
        self.assertEqual(row["by_level"][1][3], -5)
        values[0, 0, 0, 0, 0] = 1
        with self.assertRaisesRegex(ValueError, "origins"):
            decomposition(values)

    def test_sample_units_and_counts(self):
        samples = np.zeros((2, GRID + 1, POINTS, 8))
        samples[1, 234:, 11, 1] = 2e-9
        samples[1, 234:, 11, 6] = 1e-9
        samples[1, 234:, 11, 7] = 3
        data = summarize(samples, 234)
        self.assertEqual(data[0][11], [1, 2, 0, -1, 0, 0, 3])
        self.assertEqual(data[1][11][-1], 0)
        with self.assertRaisesRegex(ValueError, "same opening"):
            summarize(samples, 235)
        samples[1, 235, 11, 7] = 0
        with self.assertRaisesRegex(ValueError, "counts"):
            summarize(samples, 234)
