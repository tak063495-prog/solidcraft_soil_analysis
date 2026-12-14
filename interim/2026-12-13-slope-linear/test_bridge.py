import copy
import gzip
import json
import unittest

import numpy as np
from bridge_audit import ARCHIVE, inspect, read_evidence
from bridge_balance import confirm, derivatives
from bridge_build import INPUTS, ORIGIN
from bridge_search import bracket, propose
from bridge_step import H
from compare import load


class BridgeTests(unittest.TestCase):
    def test_all_4082_profiles_replay_from_the_same_parent(self):
        from bridge_scan import SCAN, read_scan
        from bridge_scan import inspect as scan_inspect

        logs, vectors, repeats = read_scan()
        report = scan_inspect(logs, vectors, repeats)
        self.assertEqual(report, load(SCAN / "summary.json"))
        self.assertEqual([len(p["points"]) for p in report["paths"]], [11, 7, 5])
        for pos, field, value in [
            (0, "file", ""),
            (2, "load", ""),
            (4, "data", ""),
            (-1, "force", 0.0),
        ]:
            changed = repeats.copy()
            changed[pos] = repeats[pos] | {field: value}
            with self.assertRaises(ValueError):
                scan_inspect(logs, vectors, changed)
        with self.assertRaises(ValueError):
            scan_inspect(logs, [vectors[1], *vectors[1:]], repeats)
        broken = copy.deepcopy(logs)
        broken[0][-1]["samples"] -= 1
        with self.assertRaises(ValueError):
            scan_inspect(broken, vectors, repeats)

    def test_offline_sections_match_checkpoints(self):
        from bridge_view import PAGE, render

        page = PAGE.read_bytes()
        raw = page.split(b'<script id="data" type="application/json">', 1)[1].split(
            b"</script>", 1
        )[0]
        data = json.loads(raw)
        self.assertEqual(render(data), page)
        self.assertEqual(data["info"]["solver"], load(ARCHIVE / "build.json")["binary"])
        steps = []
        for frame in data["frames"]:
            s = frame["summary"]
            i = s["generation"]
            steps.append(i)
            self.assertEqual(s["progress"], i * H)
            self.assertLessEqual(s["assembled_ratio"], 1e-8)
            self.assertAlmostEqual(s["assembled_ratio"], s["residual"], delta=1e-11)
            self.assertAlmostEqual(s["assembled_peak"], s["strain_max"], delta=1e-12)
            if i == 4068:
                self.assertEqual(s["sha256"], ORIGIN)
                self.assertEqual((s["accepted"], s["rejected"]), (94, 8))
            else:
                sealed = load(ARCHIVE / str(i) / "summary.json")["sealed"]
                if i == 4096:
                    from bridge_hold_record import EVIDENCE

                    final = load(EVIDENCE / "4096.json")
                    self.assertEqual(s["sha256"], final["result"])
                    self.assertEqual(s["checkpoint_sha256"], sealed["file"])
                    self.assertEqual(
                        s["hold_solver"],
                        final["recomputed"]["identity"]["solver_binary_sha256"],
                    )
                else:
                    self.assertEqual(s["sha256"], sealed["file"])
                self.assertEqual(s["run_sha256"], sealed["run"])
                self.assertEqual(
                    s["residual"], sealed["attempt"]["relative_force_residual"]
                )
                self.assertEqual(s["strain_max"], sealed["strain"])
                self.assertEqual(
                    (s["accepted"], s["rejected"]), (sealed["accepted"], 7)
                )
        self.assertGreaterEqual(steps[-1], 4094)
        self.assertEqual(steps, list(range(4068, steps[-1] + 1)))

    def test_reference_gradients_reproduce_quadratic_and_affine_fields(self):
        from bridge_view import section

        rule = section.volume_rule()
        d = derivatives(rule, section.EDGES)
        corners = np.vstack([np.zeros(3), np.eye(3)])
        nodes = np.vstack([corners, corners[np.array(section.EDGES)].mean(axis=1)])
        np.testing.assert_allclose(d.sum(axis=1), 0, atol=1e-14)
        np.testing.assert_allclose(
            nodes.T @ d, np.broadcast_to(np.eye(3), (27, 3, 3)), atol=1e-14
        )
        np.testing.assert_allclose(
            (nodes[:, 0] * nodes[:, 1]) @ d,
            np.column_stack([rule[:, 1], rule[:, 0], np.zeros(27)]),
            atol=1e-14,
        )

    def test_reassembled_forces_and_peak_are_independent_gates(self):
        g = {
            "attempts": [
                {"accepted": True, "relative_force_residual": 7e-9},
                {"accepted": False},
            ],
            "maximum_absolute_engineering_strain_from_seed": 0.009,
        }
        confirm(g, 7e-9, 0.009)
        for a, b in [(6e-9, 0.009), (7e-9, 0.008), (float("nan"), 0.009)]:
            with self.assertRaises(ValueError):
                confirm(g, a, b)

    def test_recorded_continuation(self):
        build = load(ARCHIVE / "build.json")
        self.assertEqual(build["inputs"], INPUTS)
        self.assertEqual(build["inputs"]["incomplete.json"], ORIGIN)
        previous = None
        folders = sorted(
            p for p in ARCHIVE.iterdir() if p.is_dir() and p.name.isdigit()
        )
        self.assertGreaterEqual(len(folders), 2)
        for index, folder in enumerate(folders, 4069):
            self.assertEqual(folder.name, str(index))
            rows, raw = read_evidence(folder)
            report = inspect(index, rows, raw, previous, build)
            self.assertEqual(report, load(folder / "summary.json"))
            path = folder / "replay.jsonl.gz"
            if index in (4069, 4070) or path.exists():
                log = [
                    json.loads(line)
                    for line in gzip.decompress(path.read_bytes()).splitlines()
                ]
                repeated = inspect(index, log, raw, previous, build, True)
                self.assertEqual(
                    repeated["sealed"], report["sealed"] | {"kind": "replayed"}
                )
            previous = report

    def test_failed_parent_is_not_relabelled_as_a_checkpoint(self):
        build = load(ARCHIVE / "build.json")
        log, raw = read_evidence(ARCHIVE / "4069")
        for i, key, value in [
            (0, "file", ""),
            (0, "producer", build["binary"]),
            (2, "from", 4067 * H),
            (2, "load", ""),
            (2, "release", ""),
            (3, "json", ""),
            (-1, "state", ""),
        ]:
            bad = copy.deepcopy(log)
            bad[i][key] = value
            with self.assertRaises(ValueError):
                inspect(4069, bad, raw, None, build)
        with self.assertRaises(ValueError):
            inspect(4069, log, raw[:-8], None, build)

    def test_invalid_resume_and_correction(self):
        build = load(ARCHIVE / "build.json")
        old = load(ARCHIVE / "4069" / "summary.json")
        log, raw = read_evidence(ARCHIVE / "4070")
        for kind, key, val in [
            ("previous", "ledger", ""),
            ("ready", "parent", ""),
            ("coordinates", "old", ""),
            ("start", "factor", 0.0),
            ("iterate", "iteration", 100),
            ("newton", "newton_iteration", 1),
            ("accepted", "relative_force_residual", 1.0),
            ("predictor", "step", ""),
        ]:
            bad = copy.deepcopy(log)
            next(row for row in bad if row["kind"] == kind)[key] = val
            with self.assertRaises(ValueError):
                inspect(4070, bad, raw, old, build)

    def test_ordered_station_predictions_and_bracket_priority(self):
        stations = [1.9, 2.2, 2.6, 3.1]

        def next_step(rows):
            return propose(rows, [], True, stations)

        start = {"status": "transverse", "factor": 1.9, "along_kn": -2}
        second = start | {"factor": 2.2, "along_kn": -1}
        self.assertEqual(next_step([]), (1.9, None))
        self.assertEqual(next_step([start]), (2.2, None))
        f, (i, j, t) = next_step([start, second])
        self.assertEqual((i, j, f), (0, 1, 2.6))
        self.assertAlmostEqual(1.9 + (2.2 - 1.9) * t, f)
        bad = second | {"status": "linear_limit", "along_kn": 1}
        self.assertEqual(next_step([start, bad]), (2.6, None))
        third = start | {"factor": 2.6, "along_kn": 1}
        f, (i, j, t) = next_step([start, second, third])
        self.assertAlmostEqual(f, 2.4)
        self.assertEqual((i, j, t), (2, 1, 0.5))
        self.assertEqual(propose([start], [], factors=[1.9]), (None, None))
        for path in [[], [0.0], [1, 1], [float("inf")], [-1], [9]]:
            with self.assertRaises(ValueError):
                propose([], [], factors=path)

    def test_adaptive_predictor_bounds_and_extrapolation(self):
        offsets = [0.02, 0.05, 0.10, 0.20]
        p = {"status": "transverse", "factor": 1.0, "along_kn": -5e-5}
        f, mix = propose([p], offsets, True)
        self.assertAlmostEqual(f, 1.0224)
        self.assertIsNone(mix)
        q = p | {"factor": f, "along_kn": -1e-5}
        f2, (i, j, t) = propose([p, q], offsets, True)
        self.assertEqual((i, j), (0, 1))
        self.assertGreater(t, 1)
        self.assertAlmostEqual(f2, 1 + t * (f - 1))
        self.assertEqual(propose([p | {"along_kn": 1.0}], offsets, True), (0.8, None))
        self.assertEqual(
            propose([p | {"status": "no_decrease"}], offsets, True), (0.98, None)
        )

    def test_unbalanced_direction_is_never_a_bracket(self):
        left = {"factor": 1.0, "status": "transverse", "along_kn": 2.0}
        right = {"factor": 0.97, "status": "no_decrease", "along_kn": -1.0}
        self.assertIsNone(bracket([left, right]))
        self.assertEqual(propose([left, right], [0.03, 0.08]), (0.92, None))
        right["status"] = "transverse"
        f, (i, j, t) = propose([left, right], [0.03])
        self.assertEqual((i, j), (0, 1))
        self.assertAlmostEqual(f, 0.98)
        self.assertAlmostEqual(t, 2 / 3)
