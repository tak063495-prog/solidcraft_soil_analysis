import copy
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from dry_capture import check, section
from entry import HERE, INTERIM, P19, encode, load_parent, parent_hash, records
from observe import observe
from parent_archive import Archive, paths, verify


class PreCall(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.inputs = Path(temp.name) / "inputs"
        subprocess.run(
            [
                sys.executable,
                INTERIM / "2026-11-22-impl-linear-solver/prepare_inputs.py",
                cls.inputs,
                "--cloud-original",
            ],
            stdout=subprocess.PIPE,
            check=True,
        )
        cls.start, cls.verdict = records()[1407]
        cls.parent = load_parent(P19 / "ordinary-named-next.json.gz")

    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.archive = Archive(self.inputs, self.root, [self.start["path"]], [272])
        self.file, self.marker = paths(self.root, 1407)

    def test_saved_controls(self):
        stored = json.loads((HERE / "evidence/capture.json").read_bytes())
        self.assertEqual(check(self.inputs, self.root / "dry", create=True), stored)
        self.assertEqual(check(self.inputs, self.root / "dry"), stored)
        self.assertEqual(stored["material_batches_sent"], 0)
        self.assertEqual(stored["matched_inputs"], 8)
        self.assertEqual(stored["recovered_stops"], 0)

    def test_other_active_points_keep_order_and_do_not_change_material_batch(self):
        points = [1295, 378, 0, 29, 352, 381, 272, 351]
        archive = Archive(self.inputs, self.root, [self.start["path"]], points)
        archive.begin(self.start, self.parent)
        data, prepared = verify(archive.geom, self.root, self.start, self.verdict)
        self.assertFalse(prepared)
        self.assertEqual([r["request"]["point"] for r in data["rows"]], points)
        original = json.loads((HERE / "evidence/capture.json").read_bytes())[
            "controls"
        ][0]
        self.assertEqual(data["batch_sha256"], original["batch_sha256"])
        for i, row in zip(points, data["rows"], strict=True):
            self.assertEqual(
                (row["active_element"], row["quadrature_point"]), divmod(i, 27)
            )
            self.assertEqual(
                row["parent_state"], self.parent["active_material_states"][i]
            )
        self.assertEqual(data["rows"][1]["physical_stress_exponent"], -2971)

    def test_invalid_active_point_numbers(self):
        for points in ([], [-1], [True], [0.0], [1, 1], [1296]):
            with (
                self.subTest(points=points),
                self.assertRaisesRegex(ValueError, "invalid selection"),
            ):
                Archive(self.inputs, self.root, [self.start["path"]], points)

    def test_before_dispatch_interruption_and_no_clobber(self):
        self.assertIsNone(
            self.archive.begin(self.start | {"path": "other"}, self.parent)
        )
        self.assertFalse(self.file.exists())
        pending = self.archive.begin(self.start, self.parent)
        data, receipt = verify(self.archive.geom, self.root, self.start)
        self.assertFalse(receipt)
        self.assertEqual(encode(data["parent"]), encode(self.parent))
        self.assertEqual(data["points"], [272])
        before = self.file.read_bytes()
        with self.assertRaises(FileExistsError):
            self.archive.begin(self.start, self.parent)
        self.assertEqual(self.file.read_bytes(), before)
        with self.assertRaisesRegex(ValueError, "batch"):
            pending.before_send(b"wrong")
        self.assertFalse(self.marker.exists())
        with self.assertRaisesRegex(ValueError, "predictor"):
            verify(
                self.archive.geom,
                self.root,
                self.start | {"width_m": self.start["width_m"] / 2},
            )
        with self.assertRaisesRegex(ValueError, "rejected parent"):
            verify(
                self.archive.geom,
                self.root,
                self.start,
                self.verdict | {"accepted": False},
            )
        with self.assertRaisesRegex(ValueError, "partition"):
            verify(
                self.archive.geom,
                self.root,
                self.start,
                self.verdict | {"iterations": []},
            )

    def test_first_transport_only_and_method_isolation(self):
        sent = []

        def stop(args, *, input, capture_output):
            sent.append(input)
            raise ArithmeticError("simulated material failure")

        model = section(self.archive.geom, stop)
        pending = self.archive.begin(self.start, self.parent)
        self.assertIs(observe(model), model)
        trial = observe(model, pending)
        original_fn = model.evaluate.__func__
        self.assertIs(original_fn.__globals__["subprocess"].run, stop)
        self.assertIsNot(trial.evaluate.__func__, original_fn)
        old = self.parent["active_material_states"]
        du = self.start["width_m"] * np.asarray(self.parent["secant"][:-1])
        counts = np.ones(1296, dtype=int)
        self.assertIsNone(trial.evaluate(old, du, counts))
        with self.assertRaisesRegex(ValueError, "unexpected first"):
            trial.evaluate(old, du * 0.9, counts)
        self.assertFalse(sent)
        with self.assertRaisesRegex(ArithmeticError, "simulated"):
            trial.evaluate(old, du, counts)
        original = self.marker.read_bytes()
        self.assertTrue(
            verify(self.archive.geom, self.root, self.start, self.verdict)[1]
        )
        with self.assertRaisesRegex(ArithmeticError, "simulated"):
            trial.evaluate(old, du * 0.9, counts)
        self.assertEqual(len(sent), 2)
        self.assertNotEqual(*sent)
        self.assertEqual(original, self.marker.read_bytes())
        self.assertIs(model.evaluate.__func__, original_fn)
        self.marker.write_bytes(original + b" ")
        with self.assertRaisesRegex(ValueError, "receipt"):
            verify(self.archive.geom, self.root, self.start)

    def test_parent_and_record_corruption(self):
        other = copy.deepcopy(self.parent)
        other["active_material_states"][1271]["void_ratio"] += 1e-6
        with self.assertRaisesRegex(ValueError, "parent"):
            self.archive.begin(self.start, other)
        self.assertFalse(self.file.exists())
        other["displacement_m"].pop()
        other["state_hash"] = parent_hash(other)
        with self.assertRaisesRegex(ValueError, "incomplete parent"):
            self.archive.begin(self.start | {"parent_hash": other["state_hash"]}, other)
        self.assertFalse(self.file.exists())
        self.archive.begin(self.start, self.parent)
        data = json.loads(gzip.decompress(self.file.read_bytes()))
        data["rows"][0]["request"]["strain"][1] += 1e-12
        self.file.write_bytes(gzip.compress(encode(data)))
        with self.assertRaisesRegex(ValueError, "predictor"):
            verify(self.archive.geom, self.root, self.start)

    def test_small_width_and_counterfeit_paths(self):
        start = self.start | {"width_m": self.start["width_m"] / 128}
        self.archive.begin(start, self.parent)
        data, seen = verify(self.archive.geom, self.root, start)
        self.assertFalse(seen)
        self.assertEqual(data["rows"][0]["global_iteration_zero_based"], 0)
        with self.assertRaisesRegex(ValueError, "unexpected repartition"):
            verify(self.archive.geom, self.root, start, self.verdict)
        for value in [True, 0, "../x"]:
            with self.assertRaises(ValueError):
                paths(self.root, value)


if __name__ == "__main__":
    unittest.main()
