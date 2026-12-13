import hashlib
import json
import unittest

import numpy as np
from batch import HERE, LEVELS, ORDER, PC, STRESS
from doubling import LIMIT, choose
from doubling_tangents import extrapolate, plan
from entry_doubling import identity, source
from tangents import WIDTHS


def read(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def row(current, *, tangent=1.0, pc=1.0):
    return {
        "error": None,
        "update": {"state": {STRESS: [current] * 6, PC: pc}},
        ORDER: [tangent] * 36,
    }


class Selection(unittest.TestCase):
    def test_require_two_successes_after_failure_and_never_consult_reference(self):
        series = {1: row(1.0), 2: {"error": "line search"}, 4: row(1.0), 8: row(1.0)}
        factor, cost, record = choose(series)
        self.assertEqual((factor, cost), (8, 15))
        self.assertEqual(max(record.values()), 0.0)
        series = {f: row(float(f)) for f in LEVELS}
        series[128] = series[256] = series[64]
        self.assertEqual(choose(series), (None, sum(LEVELS), None))

    def test_pressure_and_tangent_each_can_force_refinement(self):
        series = {
            1: row(1.0, pc=1.01),
            2: row(1.0),
            4: row(1.0, tangent=1.05),
            8: row(1.0, tangent=1.05),
        }
        self.assertEqual(choose(series)[:2], (8, 15))
        series[8] = row(1.0009, tangent=1.05)
        self.assertLess(choose(series)[2]["stress"], LIMIT)

    def test_unique_derivative_probes_and_incomplete_policy(self):
        calls = [
            ({"count": 1, "id": "first", "point": 272}, None),
            ({"count": 1, "id": "second", "point": 351}, None),
        ]
        levels = {f: [row(min(f, 8)), row(1)] for f in LEVELS}
        unique, methods = plan(calls, levels)
        self.assertEqual(unique, [(0, 16), (1, 16), (1, 2)])
        self.assertEqual(methods["selected"], [(0, 16), (1, 2)])
        levels = {f: [row(float(f)), row(1)] for f in LEVELS}
        with self.assertRaisesRegex(ValueError, "incomplete"):
            plan(calls, levels)

    def test_second_order_cancellation_and_zero_norm(self):
        k = np.arange(1, 37, dtype=float).reshape(1, 6, 6)
        a, b = extrapolate(k + 0.01, k + 0.0001, k)
        self.assertLess(a[0], 1e-14)
        self.assertLess(b[0], 1e-14)
        with self.assertRaisesRegex(ValueError, "invalid extrapolation"):
            extrapolate(k * 0, k * 0, k)

    def test_all_p9_calls_are_counted_including_failures_and_cost(self):
        data = read("doubling")
        self.assertEqual(
            data["baseline_sha256"],
            hashlib.sha256((HERE / "comparison.json").read_bytes()).hexdigest(),
        )
        self.assertEqual(set(data["references"]), {"128", "256"})
        for ref in data["references"].values():
            self.assertEqual(ref["errors"], 0)
        groups = data["groups"]
        self.assertEqual(groups["all"]["selections"], {"8": 23, "16": 84, "32": 741})
        self.assertEqual(groups["all"]["methods"]["1"]["missing"], 112)
        self.assertEqual(groups["all"]["methods"]["8"]["outside_target"], 825)
        for key, group in groups.items():
            self.assertEqual(group["count"], sum(group["selections"].values()))
            for method, r in group["methods"].items():
                self.assertEqual(r["compared"] + r["missing"], group["count"])
                self.assertEqual(
                    r["within_target"] + r["outside_target"], r["compared"]
                )
                if method in ("selected", "16", "128"):
                    self.assertEqual(r["within_target"], group["count"])
                    for maximum in r["maximum"].values():
                        self.assertLessEqual(maximum["value"], LIMIT)
                if key == "all":
                    self.assertEqual(
                        r["requested_substeps"],
                        sum(
                            s["methods"][method]["requested_substeps"]
                            for k, s in groups.items()
                            if k != "all"
                        ),
                    )
        self.assertEqual(
            groups["all"]["methods"]["selected"]["requested_substeps"], 50667
        )
        self.assertEqual(groups["all"]["methods"]["16"]["requested_substeps"], 14672)

    def test_p20_parent_and_probe_provenance(self):
        data = read("entry-doubling")
        calls, _ = source()
        self.assertEqual(data["unique_inputs"], len({identity(c) for c, _ in calls}))
        self.assertEqual(data["unique_inputs"], 8)
        self.assertEqual(data["shared_with_p9"], 0)
        self.assertEqual(data["scores"]["methods"]["1"]["outside_target"], 8)
        for (call, _), x in zip(calls, data["entries"], strict=True):
            self.assertEqual(call["id"], x["id"])
            self.assertEqual(x["factor"], 32)
            self.assertGreater(x["original"]["tangent"], 0.18)
            self.assertLess(max(x["fixed_16"].values()), LIMIT)
            self.assertLess(max(x["chosen"].values()), LIMIT)
        self.assertEqual(data["probe_sha256"], read("doubling")["probe_sha256"])

    def test_unmodified_four_width_counts_and_separate_corrections(self):
        data = read("doubling-tangents")
        self.assertEqual(
            data["probe_sha256"], read("tangent-check")["binary"]["sha256"]
        )
        for name, count, partitions in (("P9", 848, 1612), ("P20", 8, 16)):
            series = data[name]
            self.assertEqual(series["distinct_partitions"], partitions)
            for method, rows in series["methods"].items():
                tail = 8 if name == "P20" else 847 if method == "fixed_16" else 844
                self.assertEqual(tuple(r["width"] for r in rows), WIDTHS)
                self.assertEqual([r["both"] for r in rows], [0, count, count, tail])
                for r in rows:
                    self.assertFalse(r["failed"])
                    self.assertFalse(r["plastic_count_changes"])
                    self.assertEqual(count - r["both"], len(r["unmet_ids"]))
                paired = series["richardson_diagnostic"][method]
                self.assertEqual([r["both"] for r in paired], [count, count, tail])
                self.assertEqual(tuple(r["fine_width"] for r in paired), WIDTHS[1:])


if __name__ == "__main__":
    unittest.main()
