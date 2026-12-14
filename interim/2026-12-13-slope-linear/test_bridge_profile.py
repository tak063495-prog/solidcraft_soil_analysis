import copy
import gzip
import json
import unittest

import numpy as np
from bridge_limit import guess, project
from bridge_limit_audit import PROFILE, inspect, read_profile
from bridge_scan import inspect as scan_inspect
from bridge_scan import read_scan
from bridge_step import Probe
from compare import load


class ProfileTests(unittest.TestCase):
    def test_alternate_4085_solution_has_the_same_parent_and_independent_replay(self):
        from bridge_audit import ARCHIVE, read_evidence
        from bridge_audit import inspect as audit

        side = ARCHIVE.parent / "cross-4085"
        parent = load(ARCHIVE / "4084" / "summary.json")
        build = load(ARCHIVE / "build.json")
        trace, vector = read_evidence(side)
        result = audit(4085, trace, vector, parent, build)
        self.assertEqual(result, load(side / "summary.json"))
        logs = [
            json.loads(s)
            for s in gzip.decompress(
                (side / "replay.jsonl.gz").read_bytes()
            ).splitlines()
        ]
        replay = audit(4085, logs, vector, parent, build, True)
        self.assertEqual(replay["sealed"], result["sealed"] | {"kind": "replayed"})

        def u(stage):
            return np.frombuffer(read_evidence(ARCHIVE / str(stage))[1], "<f8")

        diff = np.frombuffer(vector, "<f8") - u(4085)
        self.assertAlmostEqual(np.max(np.abs(diff)), 2.2840284068584293e-8, delta=1e-17)
        self.assertAlmostEqual(
            np.linalg.norm(diff) / np.linalg.norm(u(4085) - u(4084)),
            0.0005575670899701367,
            delta=1e-14,
        )
        self.assertEqual(
            load(ARCHIVE / "4086" / "summary.json")["parent"],
            load(ARCHIVE / "4085" / "summary.json")["sealed"]["state"],
        )

    def test_offline_chart_uses_each_accepted_force_and_no_invalid_load(self):
        from bridge_profile import PAGE, collect, render

        data = collect()
        self.assertEqual(PAGE.read_bytes(), render(data))
        self.assertEqual(
            [len(d["points"]) for d in data], [23, 29, 18, 32, 7, 28, 6, 15, 10, 6]
        )
        for group in data[:7]:
            points = group["points"]
            self.assertEqual(points[-1][3], "accepted")
            self.assertLessEqual(points[-1][4], 1e-8)
            self.assertTrue(all(p[4] > 1e-8 for p in points[:-1]))
        for group, count in zip(data[7:], [12, 8, 2], strict=True):
            profile = group["points"]
            self.assertEqual(sum(p[5] is not None for p in profile), count)
            for p in profile:
                if p[3] != "transverse":
                    self.assertEqual(p[5:], [None, None])
        self.assertEqual([d["interrupted"] for d in data[7:]], [None, 2.5, None])
        self.assertEqual(data[-1]["trials"], 410)

    def test_interrupted_load_profile_keeps_the_unfinished_station(self):
        log, *rest = read_profile(index=4092)
        report = inspect(log, *rest, index=4092)
        self.assertEqual(report["last_id"], 215)
        self.assertEqual(report["attempts"], 192)
        self.assertEqual(report["balanced"], 8)
        self.assertLess(
            max(r["gravity"] for r in report["points"] if r["status"] == "transverse"),
            4092 / 4096,
        )
        with self.assertRaises(ValueError):
            inspect(log[:-1], *rest, index=4092)

    def test_probes_never_submit_a_candidate(self):
        worker = Probe.__new__(Probe)
        with self.assertRaises(ValueError):
            worker.send(b"", 5)
        with self.assertRaises(ValueError):
            worker.finish(None)

    def test_projection_preserves_forces_perpendicular_to_the_load(self):
        holding = np.array([3.0, 4.0, 0.0])
        residual = np.array([0.0, 0.0, 0.001]) - 0.05 * holding
        g, ratio = project(residual, 0.80, holding, 6.0)
        self.assertAlmostEqual(g, 0.75)
        self.assertAlmostEqual(ratio, 0.001 / 4.5)
        for axis, norm in [(np.zeros(3), 1), (holding, 4)]:
            with self.assertRaises(ValueError):
                project(residual, 0.8, axis, norm)

    def test_predict_only_from_nearby_balanced_points(self):
        points = [(1.0, 3.0), (2.0, 4.0)]
        self.assertEqual(guess(points, [2.5], 9, 0), (4.5, [1.0, 2.0, 1.5]))
        self.assertEqual(guess(points, [6], 9, 0), (54, None))

    def test_read_only_load_projections(self):
        log, vectors, repeat, forces = read_profile()
        report = inspect(log, vectors, repeat, forces)
        self.assertEqual(report, load(PROFILE / "summary.json"))
        self.assertEqual((len(report["points"]), report["balanced"]), (15, 12))
        self.assertTrue(all(r["force"] > 1e-8 for r in report["points"]))
        for change in [
            (2, "gravity", 0.0),
            (5, "length", 100.0),
            (-2, "gravity", 1.0),
            (-1, "balanced", 15),
        ]:
            bad = copy.deepcopy(log)
            k, key, value = change
            bad[k][key] = value
            with self.assertRaises(ValueError):
                inspect(bad, vectors, repeat, forces)
        with self.assertRaises(ValueError):
            inspect(log, vectors, repeat, [*forces[:-1], forces[-2]])

    def test_4083_stations_and_profile_have_identical_target(self):
        logs, vectors, repeat = read_scan(index=4083)
        record = scan_inspect(logs, vectors, repeat, index=4083)
        profile = load(PROFILE / "summary.json")
        self.assertEqual(record["parent"], profile["parent"])
        self.assertEqual(record["gravity"], profile["target"])
        self.assertEqual(record["span_m"], profile["span_m"])
        self.assertEqual(record["scale_kn"], profile["scale_kn"])
        self.assertEqual(record["paths"][-1]["points"][-1]["factor"], 3.13755)
        self.assertEqual(record["paths"][-1]["points"][-1]["status"], "transverse")
        self.assertLessEqual(record["paths"][-1]["points"][-1]["force"], 1e-8)
