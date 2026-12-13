import copy
import gzip
import json
import unittest

from bridge_audit import ARCHIVE, inspect, read_evidence
from bridge_build import INPUTS, ORIGIN
from bridge_search import bracket, propose
from bridge_step import H
from compare import load


class BridgeTests(unittest.TestCase):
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
