import copy
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from audit import CONTROLS, archive, audit, compare_351, controls
from entry import (
    HERE,
    INTERIM,
    P19,
    bind,
    capture,
    geometry,
    load_parent,
    normalize,
    records,
    target_ids,
)


class PredictorEntryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = tempfile.TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        inputs = Path(scratch.name) / "inputs"
        subprocess.run(
            [
                sys.executable,
                INTERIM / "2026-11-22-impl-linear-solver/prepare_inputs.py",
                inputs,
                "--cloud-original",
            ],
            stdout=subprocess.PIPE,
            check=True,
        )
        cls.geom = geometry(inputs)
        cls.ledger = records()
        cls.rows = controls(cls.geom)
        cls.parent = load_parent(P19 / "ordinary-named-next.json.gz")

    def test_only_exact_parent(self):
        first, verdict = self.ledger[1407]
        bad = copy.deepcopy(self.parent)
        bad["active_material_states"][272]["void_ratio"] += 1e-11
        with self.assertRaisesRegex(ValueError, "parent"):
            capture(self.geom, bad, first, verdict, 272)
        for t in target_ids(self.ledger):
            with self.subTest(t=t), self.assertRaisesRegex(ValueError, "parent"):
                bind(self.ledger[t][0], self.parent)
        with self.assertRaisesRegex(ValueError, "mispaired"):
            capture(self.geom, self.parent, first, self.ledger[1408][1], 272)
        with self.assertRaisesRegex(ValueError, "partition"):
            capture(
                self.geom,
                self.parent,
                first,
                verdict | {"iterations": [{"repartition": 2}]},
                272,
            )

    def test_predictor_is_the_failing_evaluation(self):
        ids = target_ids(self.ledger)
        self.assertEqual(
            ids, [1559, 1560, 1561, 1562, 1765, 1766, 1923, 1924, 1969, 1970]
        )
        modified = self.ledger.copy()
        start, end = modified[ids[0]]
        modified[ids[0]] = (
            start,
            end | {"iterations": end["iterations"] + [{"load": 0.5}]},
        )
        with self.assertRaisesRegex(ValueError, "stopping point"):
            target_ids(modified)

    def test_control_layout_and_exponents(self):
        for record in self.rows:
            self.assertIn(record["trial"], CONTROLS)
            q = record["request"]["point"]
            self.assertEqual(record["mesh_point"], q)
            self.assertEqual(
                divmod(q, 27), (record["mesh_element"], record["quadrature_point"])
            )
            self.assertIsNone(record["perturbation"])
            self.assertEqual(record["global_iteration_zero_based"], 1)
            self.assertLess(record["physical_stress_exponent"], -2800)
            self.assertEqual(record["request"]["count"], 1)
        norm, exponent = normalize(
            {
                "stress_exponent": -3615,
                "preconsolidation_pressure_kpa": 0.25,
                "effective_stress_compression_positive_kpa": [0.125] * 6,
            }
        )
        self.assertEqual(exponent, -3617)
        self.assertEqual(norm["preconsolidation_pressure_kpa"], 1)
        self.assertEqual(norm["effective_stress_compression_positive_kpa"], [0.5] * 6)
        self.assertEqual(math.ldexp(1.0, exponent), 0.0)

    def test_replay_material_records(self):
        path = HERE / "evidence"
        result = audit(path, self.rows)
        self.assertEqual(result, json.loads((path / "summary.json").read_bytes()))
        self.assertEqual(
            result["material_calls"]["directions"],
            {"native_agree": 48, "refined_agree": 48},
        )
        self.assertEqual(result["binary64_strain_matches"], 24)
        for report in result["reference_351"].values():
            self.assertTrue(all(v["outside_tolerance"] == 0 for v in report.values()))
        self.assertEqual(result["stopped_parents_recovered"], 0)
        self.assertEqual(result["global_trials_added"], 0)

    def test_reject_mismatched_predictor_or_line_search(self):
        trace = list(
            map(json.loads, (HERE / "evidence/trace.jsonl").read_bytes().splitlines())
        )
        indices = [i for i, v in enumerate(trace) if v["event"] == "begin"]
        group = trace[indices[1] : indices[2]]
        first = archive()[1407]
        first[0]["strain"][0] += 1e-15
        with self.assertRaisesRegex(ValueError, "predictor"):
            compare_351(first, group)
        first = archive()[1407]
        first[4]["alpha"] = 0.3
        with self.assertRaisesRegex(ValueError, "candidate"):
            compare_351(first, group)
