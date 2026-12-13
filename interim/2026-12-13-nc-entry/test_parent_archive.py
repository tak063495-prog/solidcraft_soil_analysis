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
from parent_archive import Archive, failed_request, paths, trial_records, verify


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

    def observe_first(self, send):
        # Leave 272 out on purpose. The response, not the selection, identifies it.
        archive = Archive(
            self.inputs, self.root, [self.start["path"]], [351], record_response=True
        )
        pending = archive.begin(self.start, self.parent)
        trial = observe(section(archive.geom, send), pending)
        du = self.start["width_m"] * np.asarray(self.parent["secant"][:-1])
        args = (self.parent["active_material_states"], du, np.ones(1296, dtype=int))
        self.assertIsNone(trial.evaluate(*args))
        self.assertFalse(pending.response.exists())
        return trial, args, pending

    def test_identify_unselected_first_failure_and_reject_wrong_response(self):
        message = b'Error: "active point 272, tangent: material update failed: midpoint local line search failed"\n'
        result = subprocess.CompletedProcess([], 1, b"", message)
        trial, args, pending = self.observe_first(lambda *args, **kw: result)
        verdict = self.verdict | {
            "accepted": False,
            "reason": message.decode(),
            "end_hash": self.start["parent_hash"],
            "lambda_after": self.start["lambda_before"],
            "iterations": [{"repartition": 4}],
        }
        with self.assertRaisesRegex(ArithmeticError, "point 272"):
            trial.evaluate(*args)
        context = (self.archive.geom, self.root, self.start)
        data, prepared = verify(*context, verdict, result=result)
        self.assertTrue(prepared)
        self.assertEqual(data["points"], [351])
        row = failed_request(*context, verdict)
        self.assertEqual(row["request"]["point"], 272)
        self.assertEqual(
            row,
            json.loads((HERE / "evidence/entry.jsonl").read_bytes().splitlines()[0]),
        )
        original = pending.response.read_bytes()
        with self.assertRaises(ArithmeticError):
            trial.evaluate(*args)
        self.assertEqual(pending.response.read_bytes(), original)
        with self.assertRaisesRegex(ValueError, "does not match"):
            verify(*context, verdict | {"reason": "wrong point"})
        with self.assertRaisesRegex(ValueError, "not the first"):
            verify(*context, verdict | {"iterations": verdict["iterations"] + [{}]})
        with self.assertRaisesRegex(ValueError, "changed material"):
            verify(
                *context,
                verdict,
                result=subprocess.CompletedProcess([], 1, b"x", message),
            )
        altered = json.loads(original)
        altered["prepared_sha256"] = "0" * 64
        pending.response.write_bytes(encode(altered) + b"\n")
        with self.assertRaisesRegex(ValueError, "different response"):
            verify(*context, verdict)

    def test_preparation_alone_does_not_prove_a_response(self):
        def broken(*args, **kwargs):
            raise OSError("child did not launch")

        trial, args, pending = self.observe_first(broken)
        with self.assertRaises(OSError):
            trial.evaluate(*args)
        self.assertTrue(self.marker.exists())
        self.assertFalse(pending.response.exists())
        with self.assertRaisesRegex(ValueError, "missing material response"):
            failed_request(self.archive.geom, self.root, self.start, self.verdict)

    def test_separate_ledger_cannot_combine_trials(self):
        path = self.root / "ledger.jsonl"
        path.write_bytes(encode(self.start) + b"\n" + encode(self.verdict) + b"\n")
        self.assertEqual(trial_records(path, 1407), [self.start, self.verdict])
        for rows in (
            [self.start],
            [self.verdict, self.start],
            [self.start, self.verdict, self.verdict],
            [self.start, self.verdict | {"total": 1407.0}],
        ):
            path.write_bytes(b"".join(encode(r) + b"\n" for r in rows))
            with self.assertRaisesRegex(ValueError, "one start"):
                trial_records(path, 1407)

    def test_first_batch_summary_is_bound_to_point_runs(self):
        from entry import sha

        raw = (HERE / "evidence/first-batch.json").read_bytes()
        report = json.loads((HERE / "evidence/all-responses.json").read_bytes())
        expected = json.loads(
            (INTERIM / "2026-12-13-mcc-linesearch/other-points.json").read_bytes()
        )
        self.assertEqual(report["first_batch_sha256"], sha(raw))
        self.assertEqual(report["separate_point_receipt"], expected["levels"]["1"])
        self.assertEqual(
            (report["matched_points"], report["tangent_components"]), (5184, 186624)
        )
        for record in json.loads(raw)["controls"]:
            old = expected["parents"][str(record["trial"])]
            self.assertEqual(
                (record["parent"], record["request"]), (old["parent"], old["batch"])
            )
            self.assertEqual(record["matched_points"], [272, 351])
        self.assertEqual(report["recovered_stopped_parents"], 0)
        self.assertEqual(report["global_trials"], 0)

    def test_successful_child_does_not_imply_a_valid_or_accepted_state(self):
        result = subprocess.CompletedProcess([], 0, b"invalid json", b"")
        trial, args, pending = self.observe_first(lambda *args, **kw: result)
        with self.assertRaises(json.JSONDecodeError):
            trial.evaluate(*args)
        self.assertTrue(pending.response.exists())
        verify(self.archive.geom, self.root, self.start, result=result)
        with self.assertRaisesRegex(ValueError, "did not fail"):
            failed_request(self.archive.geom, self.root, self.start, self.verdict)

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
