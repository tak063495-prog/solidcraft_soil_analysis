import base64
import json
import unittest

import numpy as np
from route_report import (
    COUNT,
    GRID,
    HASHES,
    HERE,
    LEVELS,
    PAGE,
    PATHS,
    STAGES,
    bundle,
    extract,
    measured,
    read,
    render,
    sha,
)


def series(item):
    def decode(key, dtype, n):
        binary = base64.b64decode(item[key], validate=True)
        return np.frombuffer(binary, dtype=dtype).reshape(COUNT, n)

    return decode("signals", "<f8", 7), decode("counts", "u1", 3)


def saved():
    page = PAGE.read_text(encoding="utf8")
    data = page.split('<script id="data" type="application/json">', 1)[1].split(
        "</script>", 1
    )[0]
    return json.loads(data)


class Routes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = saved()
        cls.inputs = bundle()

    def test_report_roundtrip(self):
        self.assertEqual(render(self.data), PAGE.read_bytes())
        self.assertEqual(self.data["cases"].encode(), self.inputs["cases.csv"])
        self.assertEqual(self.data["keys"], list(STAGES))
        for r, (route, (file, factors)) in zip(
            self.data["routes"], PATHS.items(), strict=True
        ):
            self.assertEqual(
                (r["id"], r["report"], r["targets"]), (route, file, list(factors))
            )
            self.assertEqual(r["reportSha"], HASHES[route])
            self.assertEqual(sha(HERE / file), HASHES[route])
            for k, v in extract(read(HERE / file)).items():
                self.assertEqual(r[k], v)

    def test_all_states_and_transitions(self):
        expected = [(231, 235), (233, 237), (236, 239), (236, 239)]
        for r, (first, full) in zip(self.data["routes"], expected, strict=True):
            self.assertEqual(
                (r["closing"]["first"], r["closing"]["full"]), (first, full)
            )
            for z, n in zip(r["levels"], LEVELS, strict=True):
                self.assertEqual(z["n"], n)
                self.assertEqual(z["file"], f"{r['id']}-n{n}.json")
                self.assertEqual(self.inputs[z["file"]], z["input"].encode())
                signals, counts = series(z)
                self.assertTrue(np.isfinite(signals).all())
                self.assertTrue((counts.sum(axis=1) == 32).all())
                self.assertTrue((np.diff(signals[:, 6]) >= 0).all())
                factors = [0, 0] + [
                    s["target_factor"] for s in json.loads(z["input"])["stages"]
                ]
                t = np.interp(np.arange(1, COUNT + 1) / GRID, np.arange(8), factors)
                np.testing.assert_array_equal(
                    signals[:, :2], t[:, None] * np.array([0.02, 0.012]) * 1000
                )
                contacts = 32 - counts[3 * GRID : 4 * GRID, 0].astype(int)
                self.assertTrue((np.diff(contacts) >= 0).all())
                self.assertEqual(np.argmax(contacts > 0) + 1, first)
                self.assertEqual(np.argmax(contacts == 32) + 1, full)
                self.assertEqual(
                    contacts[first - 1 : full].tolist(), r["closing"]["contact_counts"]
                )
        a, b = self.data["routes"][-2:]
        for l, r in zip(a["levels"], b["levels"], strict=True):
            for x, y in zip(series(l), series(r), strict=True):
                np.testing.assert_array_equal(x[: 4 * GRID], y[: 4 * GRID])
                self.assertFalse(np.array_equal(x, y))

    def test_reject_inconsistent_measurements(self):
        cfg = json.loads(self.inputs["original-n256.json"])
        values = {
            name: np.zeros(shape)
            for name, shape in {
                "u": (COUNT, 9, 3),
                "reaction": (COUNT, 9, 3),
                "contact_status": (COUNT, 32),
                "gap": (COUNT, 32),
                "accumulated": (COUNT, 32),
            }.items()
        }

        class History:
            def grid(self, name, n):
                return values[name]

        def run():
            measured(History(), cfg, list(range(9)))

        with self.assertRaisesRegex(ValueError, "prescribed"):
            run()
        for stage in cfg["stages"]:
            stage["target_factor"] = 0
        run()
        for name, v, msg in [
            ("reaction", np.nan, "nonfinite"),
            ("gap", np.inf, "nonfinite"),
            ("contact_status", 3, "contact"),
            ("accumulated", 1, "slip"),
        ]:
            values[name].flat[0] = v
            with self.assertRaisesRegex(ValueError, msg):
                run()
            values[name].flat[0] = 0
