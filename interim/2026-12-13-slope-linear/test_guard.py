import copy
import unittest

import growth
import guard
from compare import events, load
from experiment import HERE
from guard_audit import parse, summary

FOLDER = HERE / "guard-evidence"


class PartitionGuard(unittest.TestCase):
    def test_isolation(self):
        self.assertEqual(
            [
                name
                for name, digest in guard.manifest().items()
                if digest != growth.manifest()[name]
            ],
            [growth.STAGES],
        )
        self.assertEqual(guard.PLAN, ["x8"])
        with self.assertRaisesRegex(ValueError, "wrong growth source"):
            guard.install(b"not the original")

    def test_retained(self):
        result = load(FOLDER / "summary.json")
        end = result.pop("endpoint")
        self.assertEqual(summary(FOLDER), result)
        self.assertEqual(result["adopted"], 0)
        self.assertEqual(result["peak_partitions"], 1)
        self.assertEqual(result["reset_iterations"], [])
        self.assertEqual(result["additional_evaluations"], 18)
        self.assertEqual(result["trial"]["corrections"], 11)
        self.assertEqual(result["trial"]["completed_gmres_iterations"], 7211)
        self.assertEqual(end["last_return"]["mismatches"], 104)
        self.assertEqual(end["last_return"]["count"], 129600)
        self.assertAlmostEqual(
            end["fields"]["displacement_m"]["relative_norm"], 6.4466518e-6, delta=1e-13
        )
        self.assertEqual(
            result["outcome"]["control"],
            load(growth.EVIDENCE / "x8/summary.json")["outcome"]["control"],
        )

    def test_probe_records(self):
        entries = events(FOLDER / "x8.jsonl")
        _, probes = parse(entries)
        self.assertEqual(len(probes), 9)
        self.assertEqual(probes[0]["changed"], 3806)
        self.assertTrue(all(p["base_norm"] < p["candidate_norm"] for p in probes))
        start = entries.index(probes[0])
        for offset, key, value in [
            (0, "iteration", 2),
            (0, "alpha", 0.3),
            (0, "old_relative", 0),
            (0, "candidate_norm", 0),
            (0, "candidate_norm", float("nan")),
            (0, "adopt", True),
            (0, "changed", 0),
            (1, "alpha", 1),
        ]:
            bad = copy.deepcopy(entries)
            bad[start + offset][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                parse(bad)

    def test_enlarged_partition_requires_restart(self):
        entries = events(FOLDER / "x8.jsonl")
        probe = next(i for i, a in enumerate(entries) if a["kind"] == "partition_probe")
        following = next(
            i for i in range(probe, len(entries)) if entries[i]["kind"] == "newton"
        )
        part = entries[: probe + 1] + [entries[following]]
        part[probe].update(adopt=True, candidate_norm=0.0)
        with self.assertRaisesRegex(ValueError, "rollback"):
            parse(part)
        part[-1]["maximum_material_partitions"] = part[probe]["proposed_max"]
        with self.assertRaisesRegex(ValueError, "restart"):
            parse(part)
        part[-1]["relative_force_residual"] = part[2]["relative_force_residual"]
        self.assertTrue(parse(part)[1][0]["adopt"])


if __name__ == "__main__":
    unittest.main()
