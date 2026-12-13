"""Cross-check archived 3-D probes and the independent spatial certificates."""

import hashlib
import json
import unittest

import numpy as np
from normal_paths import P8, sources
from open_view import PAGE, ROOT, payload, render, triangles
from pressure_report import HASHES, HERE, digest, geometry, load, report
from tangent_path import SOLVER


class ArchiveTests(unittest.TestCase):
    def test_map_archive(self):
        self.assertEqual(PAGE.read_bytes(), render())
        self.assertEqual(len(payload()["fields"]), 16)
        mesh = triangles()
        self.assertEqual(len(np.unique(mesh.reshape(-1, 2), axis=0)), 65**2)
        self.assertEqual(len(np.unique(mesh.sum(axis=1), axis=0)), 8192)

    def test_normals(self):
        for depth in (4, 5, 6):
            record = load(HERE / "duffy-normal" / f"depth-{depth}.json")
            data = HERE / f"duffy-{depth}" / "comparison.json"
            self.assertEqual(record["comparison"], digest(data))
            self.assertEqual(record["source"], digest(HERE / "normal_partial.rs"))
            for s, entry in record["sides"].items():
                self.assertEqual(entry["audit"], load(data)["sides"][s]["audit"])
                self.assertEqual(entry["all"]["below_with_normal_only"], 4156)
                self.assertEqual(len(entry["partial"]), 182)
                self.assertLess(entry["all"]["peak_upper_1e-15"]["value"], 100000)
                self.assertEqual(
                    sum(x["count"] for x in entry["stages"].values()), 4156
                )
            self.assertIsNone(record["full_history_relative_upper"])

    def test_shared_point_replay(self):
        folder = HERE / "duffy-6"
        self.assertEqual(
            report(folder, 9, shear_depth=6), load(folder / "comparison.json")
        )
        kernel = (
            SOLVER.read_bytes().split(b"fn main() {")[0]
            + (HERE / "duffy_triplet.rs.inc").read_bytes()
        )
        for side in HASHES:
            meta = load(HERE / f"duffy-triplet-{side}.json")
            self.assertEqual(meta["pair"], digest(HERE / f"duffy-pair-{side}.json"))
            self.assertEqual(meta["source"], hashlib.sha256(kernel).hexdigest())
            self.assertEqual(
                meta["record"], load(ROOT / "travel-6-9.json")["sides"][side]["record"]
            )
            # The live Windows file was written with CRLF, without a trailing newline.
            raw = (
                json.dumps(load(folder / side / "record.json"), indent=2)
                .replace("\n", "\r\n")
                .encode()
            )
            self.assertEqual(meta["record"], hashlib.sha256(raw).hexdigest())
            self.assertIsNone(meta["full_history_relative_upper"])
            for k, out in meta["grids"].items():
                all_steps = out["groups"]["all"]
                self.assertEqual(all_steps["tangent6"]["over"], 0 if k == "6" else 780)
                self.assertEqual(all_steps["tangent6"]["steps"], 4156)
                self.assertLess(all_steps["cosine"], 0)
                self.assertLess(
                    all_steps["slip_56"]["difference"], all_steps["difference_45"]
                )
                self.assertEqual(out["groups"]["anchors"]["tangent6"]["steps"], 448)

    def test_every_open_probe_against_its_own_triangle(self):
        g = geometry()
        mesh = triangles() / 64
        a, b, c = mesh.transpose(1, 0, 2)
        matrices = np.stack((b - a, c - a), axis=2)
        inv = np.linalg.inv(matrices)
        weights = np.einsum("kij,nkj->nki", inv, g.positions[:, None, :2] - a)
        inside = (weights.min(axis=2) >= -1e-14) & (weights.sum(axis=2) <= 1 + 1e-14)
        self.assertTrue(np.all(inside.sum(axis=1) >= 1))
        for side in HASHES:
            clock = sources(g, side)[0]
            anchors = np.flatnonzero((clock[:, 1] * 64) % 1 == 0) + 1
            slip = {}
            for k in ("p8", 4, 5, 6):
                base = P8 if k == "p8" else HERE / f"duffy-{k}"
                with np.load(base / side / "principal.npz", allow_pickle=False) as data:
                    np.testing.assert_array_equal(data["position"], g.positions)
                    slip[str(k)] = data["slip"][:, :, :2]
            with np.load(ROOT / "open-field-6.npz", allow_pickle=False) as fields:
                for key, bounds in fields.items():
                    sign, left, right, first = key.split("_")
                    if sign != side:
                        continue
                    last = {"1050": 2002, "3614": 3705}[first]
                    chosen = (anchors >= int(first)) & (anchors <= last)
                    self.assertGreater(chosen.sum(), 0)
                    delta = abs(slip[left][chosen] - slip[right][chosen])
                    for i, mask in enumerate(inside):
                        self.assertTrue(
                            np.all(delta[:, i] <= bounds[mask].min(axis=0) / 2**44)
                        )
