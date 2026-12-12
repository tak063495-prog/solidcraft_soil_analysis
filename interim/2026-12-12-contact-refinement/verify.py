"""Small deterministic checks for the separate refined solves and their audit."""

import unittest
from types import SimpleNamespace

import numpy as np
from audit import material
from refined import TILES, Trace, ref, surface


def direct(c, local, weight):
    expanded = np.kron(c, np.eye(3)).reshape(len(c), 3, -1)
    return np.einsum(
        "qci,qcd,qdj,q->ij", expanded, local, expanded, weight, optimize=True
    )


class TangentTest(unittest.TestCase):
    def test_dense_non_symmetric_and_permuted(self):
        rng = np.random.default_rng(1212)
        for n, m in ((1, 1), (31, 9), (150, 25)):
            left = rng.normal(size=(n, m))
            c = np.hstack([left, -left])[:, rng.permutation(2 * m)]
            local = rng.normal(size=(n, 3, 3))
            weight = rng.random(n)
            actual = Trace(c).tangent(local, weight)
            self.assertGreater(np.max(abs(actual - actual.T)), 1e-3)
            np.testing.assert_allclose(
                actual, direct(c, local, weight), rtol=1e-13, atol=1e-13
            )

    def test_invalid_pairs(self):
        for c in (
            [[1.0, -1.0, 0.0]],
            [[0.0, 0.0]],
            [[1.0, 1.0]],
            [[1.0, 1.0, -1.0, -1.0]],
            [[np.inf, -np.inf]],
            [[np.nan, np.nan]],
            [[1.0, -1.0], [1.0, -0.99999999999999]],
        ):
            with self.subTest(c=c), self.assertRaises(ValueError):
                Trace(np.array(c))

    def test_second_refinement_preserves_parent_area_and_centroid(self):
        for sign in TILES:
            parent = surface(sign)
            child = surface(sign, 2)
            self.assertEqual(child.area.shape, (42560,))
            np.testing.assert_array_equal(
                parent.parents.reshape(-1, 7)[:, 0], child.parents.reshape(-1, 28)[:, 0]
            )
            for g, count in [(parent, 7), (child, 28)]:
                moment = (
                    np.column_stack([g.area, g.area[:, None] * g.positions])
                    .reshape(-1, count, 4)
                    .sum(axis=1)
                )
                if count == 7:
                    first = moment
                else:
                    np.testing.assert_allclose(moment, first, atol=1e-16, rtol=1e-13)
        with self.assertRaises(ValueError):
            surface("plus", 0)

    def test_signed_surfaces(self):
        rng = np.random.default_rng(72)
        for sign in TILES:
            g = surface(sign)
            np.testing.assert_allclose(g.positions[:, 2], 0.5, atol=1e-15, rtol=0)
            self.assertEqual(len(g.area), 10640)
            c = g.scalar_c[:, np.any(g.scalar_c != 0, axis=0)]
            self.assertEqual(Trace(c).c.shape, (10640, 25))
            # Compare a nontrivial action without forming the expanded matrix.
            v = rng.normal(size=(50, 3))
            local = rng.normal(size=(len(c), 3, 3))
            target = c.T @ (g.area[:, None] * np.einsum("qij,qj->qi", local, c @ v))
            answer = Trace(c).tangent(local, g.area) @ v.ravel()
            np.testing.assert_allclose(answer, target.ravel(), atol=1e-14, rtol=1e-13)


class ReturnTest(unittest.TestCase):
    def test_independent_projection(self):
        rng = np.random.default_rng(4156)
        n = 256
        law = SimpleNamespace(
            normal=np.tile([0.0, 0.0, 1.0], (n, 1)),
            kt=np.full(n, 2e5),
            kn=np.full(n, 1e6),
            mu=np.full(n, 0.3),
        )
        old = tau = np.zeros((n, 3))
        states = set()
        for _ in range(20):
            new = rng.normal(size=(n, 3)) * 1e-4
            count = rng.integers(1, 9, size=n)
            q, slip, status = material(old, new, tau[:, :2], count)
            other, ds, labels = ref.project(law, old, tau, new[:, None, :], count)
            np.testing.assert_allclose(q, other[:, 0], rtol=1e-13, atol=1e-12)
            np.testing.assert_allclose(slip, ds[:, 0, :2], rtol=1e-13, atol=1e-17)
            np.testing.assert_array_equal(status, labels[:, 0])
            states.update(status)
            old, tau = new, q
        self.assertEqual(states, {0, 1, 2})

    def test_opening_closing_and_zero(self):
        a = np.array([[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]) * 1e-6
        b = np.array([[8.0, 0.0, 1.0], [8.0, 0.0, -1.0], [8.0, 0.0, 0.0]]) * 1e-6
        for n in (1, 2, 3, 4, 7):
            q, s, st = material(a, b, np.zeros((3, 2)), np.full(3, n))
            np.testing.assert_allclose(
                q, [[0, 0, 0], [0.3, 0, -1], [0, 0, 0]], atol=1e-13
            )
            np.testing.assert_allclose(s[:, 0], [4e-6, 2.5e-6, 8e-6], atol=1e-18)
            np.testing.assert_array_equal(st, [0, 2, 2])


class ResponseTest(unittest.TestCase):
    def test_distances_and_threshold(self):
        from response import distances

        x = np.zeros(4156)
        self.assertIsNone(distances(x)["first_at_or_above_10nm"])
        x[512] = 1e-8
        x[848] = 1.1e-8
        s = distances(x)
        self.assertEqual(s["first_at_or_above_10nm"], 513)
        self.assertEqual(s["maximum_step"], 849)
        self.assertEqual(s["count_at_or_above_10nm"], 2)
        self.assertEqual(s["stage_max_m"], [0, 1.1e-8, 0, 0, 0, 0, 0])
        for bad in (np.full(4156, -1.0), np.zeros(4155), np.full(4156, np.nan)):
            with self.assertRaises(ValueError):
                distances(bad)

    def test_opposing_contributions(self):
        from response import partition

        a = np.zeros((64, 3))
        b = np.ones_like(a)
        for c in (a, 0.75 * b, 2 * b):
            result = partition(a, b, c)
            self.assertAlmostEqual(result["cross_m6"], 2 * float(np.sum(c - b)))
            self.assertAlmostEqual(result["total_m3"], np.linalg.norm(c))
        self.assertIsNone(partition(a, b, a)["relative"])

    def test_archived_passive_children(self):
        from response import integral, references

        base, _, old = references()
        for sign in TILES:
            result = integral(sign, old[sign], base)
            self.assertEqual(len(result["by_stage"]), 7)
            total = result["total"]["quadrature_m3"]
            self.assertGreater(total, 8e-7)
            self.assertLess(total, 1e-6)
            self.assertAlmostEqual(
                total**2,
                sum(row["quadrature_m3"] ** 2 for row in result["by_stage"]),
                places=24,
            )


class RetainedTest(unittest.TestCase):
    def test_fixed_history_second_level(self):
        import json

        from series import HERE, effect, read, references

        base, clock, _ = references()
        for sign, n, q in [
            ("plus", 197834142, 2.0590459015e-7),
            ("minus", 197835427, 2.2172502342e-7),
        ]:
            meta, _, first, _ = read(HERE / sign, sign, base, clock)
            source = meta["files"]["kinematics.npz"]
            fixed = json.loads((HERE / "second" / f"fixed-{sign}.json").read_bytes())
            self.assertEqual(fixed["partitions"], n)
            # The identical end fields make the two terms cancel exactly.
            result = effect(first, first, fixed, sign, source)
            self.assertEqual(result["total"]["total_m3"], 0.0)
            self.assertAlmostEqual(result["total"]["quadrature_m3"], q, places=16)
            for key, value in [
                ("history_sha256", "unknown"),
                ("points", 10640),
                ("partitions", 0),
                ("signed_area_integral", []),
            ]:
                with self.subTest(key=key), self.assertRaises(ValueError):
                    effect(first, first, {**fixed, key: value}, sign, source)

    def test_cannot_relabel_single_refinement(self):
        from pathlib import Path

        from audit import read, references

        base, clock, _ = references()
        folder = Path(__file__).resolve().parent / "plus"
        with self.assertRaises(ValueError):
            read(folder, "plus", base, clock, 2)

    def test_positive_refined_solution(self):
        from pathlib import Path

        from compare import NATIVE, audit_record, compare, read, read_level, references
        from response import integral

        base, clock, old = references()
        folder = Path(__file__).resolve().parent / "plus"
        meta, steps, fine, maxima = read(folder, "plus", base, clock)
        audit_record(folder, "plus", meta, steps, maxima)
        self.assertEqual(int(steps[:, 6].sum()), 49458521)
        self.assertEqual(steps[:, 5].max(), 7)
        self.assertGreater(integral("plus", old["plus"], fine)["total"]["cross_m6"], 0)
        for q, slip, integral_pct in [
            (10, 0.0976409, 0.0279188),
            (16, 0.0331122, 0.0167384),
            (24, 0.0129380, 0.0081591),
            (32, 0.0058202, 0.0028087),
        ]:
            _, data = read_level(NATIVE, q, clock, base)
            result = compare(data, fine)
            self.assertAlmostEqual(result["slip"]["relative"] * 100, slip, places=6)
            self.assertAlmostEqual(
                result["own_active_signed_integral"]["relative"] * 100,
                integral_pct,
                places=6,
            )
            if q == 10:
                self.assertFalse(compare(data, old["plus"])["slip"]["within"])

    def test_refined_and_original_shifts(self):
        import json
        from pathlib import Path

        from compare import study

        def check(a, b):
            if isinstance(a, dict):
                self.assertEqual(a.keys(), b.keys())
                for k, v in a.items():
                    check(v, b[k])
            elif isinstance(a, (float, list)) and not (
                isinstance(a, list) and len(a) and isinstance(a[0], dict)
            ):
                np.testing.assert_allclose(a, b, rtol=1e-11, atol=1e-28)
            elif isinstance(a, list):
                for x, y in zip(a, b, strict=True):
                    check(x, y)
            else:
                self.assertEqual(a, b)

        d = Path(__file__).resolve().parent
        result = study(d)
        check(result, json.loads((d / "comparison.json").read_bytes()))
        self.assertEqual(
            [v["both_within_original"] for v in result["levels"]],
            [False, True, True, True],
        )
        self.assertTrue(all(v["both_within_refined"] for v in result["levels"]))
        self.assertIsNone(result["full_history_relative_upper"])
        self.assertFalse(result["continuum_certified"])
        from series import series

        last = series(d / "second")
        check(last, json.loads((d / "second/series.json").read_bytes()))
        self.assertEqual(last["point_counts"], [2660, 10640, 42560])
        self.assertEqual(last["threshold"], 0.001)
        self.assertEqual(
            [v["all_six_within"] for v in last["levels"]],
            [False, True, True, True],
        )
        self.assertEqual(last["levels"][0]["both_signs_by_level"], [False, True, True])
        self.assertIsNone(last["full_history_relative_upper"])
        self.assertFalse(last["continuum_certified"])
        for sign, side in last["sides"].items():
            effects = side["response"]["total"]
            self.assertGreater(effects["cross_m6"], 0)
            self.assertGreater(
                effects["equilibrium_response_m3"], effects["quadrature_m3"]
            )
            self.assertEqual(
                effects["total_m3"],
                side["first_vs_second"]["own_active_signed_integral"]["numerator"],
            )
            for field in ("slip", "own_active_signed_integral"):
                self.assertLess(
                    side["first_vs_second"][field]["relative"],
                    result["original_vs_refined"][sign][field]["relative"],
                )
        for k in ("slip", "own_active_signed_integral"):
            self.assertLess(
                result["refined_shift"][k]["relative"],
                result["original_shift"][k]["relative"] / 4,
            )

    def test_saved_distances_and_response(self):
        import json
        from pathlib import Path

        from response import (
            HISTORY,
            RESIDUAL,
            arrays,
            distances,
            integral,
            read,
            references,
        )

        base, clock, old = references()
        d = Path(__file__).resolve().parent
        record = json.loads((d / "response.json").read_bytes())
        values = arrays(d / "distances.npz", record["distances_sha256"])
        np.testing.assert_array_equal(values.pop("clock"), clock)
        self.assertEqual(
            {key: distances(v) for key, v in values.items()}, record["distances"]
        )
        self.assertEqual(
            (record["original_kinematics"], record["original_residual"]),
            (HISTORY, RESIDUAL),
        )
        for sign in TILES:
            self.assertEqual(distances(values[sign])["first_at_or_above_10nm"], 852)
            meta, _, fine, _ = read(d / sign, sign, base, clock)
            self.assertEqual(
                meta["files"]["kinematics.npz"], record["refined_kinematics"][sign]
            )
            actual = integral(sign, old[sign], fine)
            stored = record["signed_integral"][sign]
            for a, b in zip(
                [actual["total"], *actual["by_stage"]],
                [stored["total"], *stored["by_stage"]],
                strict=True,
            ):
                for k, v in a.items():
                    if v is None:
                        self.assertIsNone(b[k])
                    else:
                        np.testing.assert_allclose(v, b[k], rtol=1e-10, atol=1e-29)
        for key in values:
            others = sum(v for k, v in values.items() if k != key)
            self.assertTrue((values[key] <= others + 1e-18).all())

    def test_second_plus_response_and_original_miss(self):
        import json
        from pathlib import Path

        from compare import (
            NATIVE,
            ORDERS,
            audit_record,
            compare,
            read,
            read_level,
            references,
        )
        from series import effect

        d = Path(__file__).resolve().parent
        folder = d / "second" / "plus"
        base, clock, old = references()
        previous, _, first, _ = read(d / "plus", "plus", base, clock)
        meta, steps, second, maxima = read(folder, "plus", base, clock, 2)
        audit_record(folder, "plus", meta, steps, maxima)
        fixed = json.loads((folder.parent / "fixed-plus.json").read_bytes())
        response = effect(
            first, second, fixed, "plus", previous["files"]["kinematics.npz"]
        )["total"]
        self.assertGreater(response["cross_m6"], 0)
        self.assertGreater(
            response["equilibrium_response_m3"], response["quadrature_m3"]
        )
        self.assertEqual(
            response["total_m3"],
            compare(first, second)["own_active_signed_integral"]["numerator"],
        )
        for q in ORDERS:
            _, rule = read_level(NATIVE, q, clock, base)
            with self.subTest(order=q):
                flags = [
                    compare(rule, reference)["both_within"]
                    for reference in [old["plus"], first, second]
                ]
                self.assertEqual(flags, [q != 10, True, True])

    def check_hierarchy(self, sign):
        import json
        from pathlib import Path

        from hierarchy import HISTORY, arrays, references, summarize

        d = Path(__file__).resolve().parent
        _, clock, _ = references()
        folder = d / "second" / sign
        record = json.loads((folder / "hierarchy.json").read_bytes())
        self.assertEqual(record["sign"], sign)
        self.assertFalse(record["continuum_certified"])
        self.assertIsNone(record["full_history_relative_upper"])
        sources = [HISTORY[sign]] + [
            json.loads((path / "cost.json").read_bytes())["files"]["kinematics.npz"]
            for path in (d / sign, folder)
        ]
        self.assertEqual(record["kinematics_sha256"], sources)
        data = arrays(folder / "hierarchy.npz", record["distances_sha256"])
        np.testing.assert_array_equal(data.pop("clock"), clock)
        previous = json.loads((d / "response.json").read_bytes())
        first = arrays(d / "distances.npz", previous["distances_sha256"])
        np.testing.assert_array_equal(data["first"], first[sign])
        for key, value in summarize(**data).items():
            if isinstance(value, float):
                self.assertAlmostEqual(value, record[key], places=12)
            else:
                self.assertEqual(value, record[key])
        return record

    def test_plus_kinematics_hierarchy(self):
        record = self.check_hierarchy("plus")
        self.assertEqual(record["larger_second_steps"], [856, 2003, 3613, 3706])
        self.assertLess(record["larger_second_max_m"], 1e-8)
        self.assertLess(record["correction_cosine"], 0)
        self.assertEqual(
            record["distances"]["first_second"]["first_at_or_above_10nm"], 915
        )

    def test_hierarchy_triangle_and_zero(self):
        from hierarchy import summarize

        x = np.full(4156, 1e-7)
        z = np.zeros_like(x)
        self.assertIsNone(summarize(z, z, z)["second_over_first"])
        self.assertIsNone(summarize(x, z, x)["correction_cosine"])
        self.assertAlmostEqual(summarize(x, x, z)["correction_cosine"], -1)
        self.assertAlmostEqual(summarize(x, x, 2 * x)["correction_cosine"], 1)
        for a, b, c in ((x, x, 3 * x), (x, 3 * x, x)):
            with self.assertRaisesRegex(ValueError, "incompatible displacement"):
                summarize(a, b, c)

    def test_negative_displacement_hierarchy(self):
        report = self.check_hierarchy("minus")
        self.assertEqual(report["larger_second_steps"], [2003, 3613, 3706])
        self.assertLess(report["correction_cosine"], 0)
        distances = report["distances"]
        self.assertEqual(
            [
                distances[k]["first_at_or_above_10nm"]
                for k in ("coarse_first", "first_second", "coarse_second")
            ],
            [852, 912, 849],
        )
        self.assertLess(distances["coarse_first"]["at_849_m"], 1e-8)
        self.assertGreater(distances["coarse_second"]["at_849_m"], 1.1e-8)
        self.assertEqual(distances["first_second"]["count_at_or_above_10nm"], 245)

    def test_stale_audit(self):
        from pathlib import Path

        from compare import audit_record, read, references

        base, clock, _ = references()
        folder = Path(__file__).resolve().parent / "plus"
        meta, steps, _, maxima = read(folder, "plus", base, clock)
        steps[0, 6] += 1
        with self.assertRaises(ValueError):
            audit_record(folder, "plus", meta, steps, maxima)
        meta["files"]["kinematics.npz"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "stale replay"):
            audit_record(folder, "plus", meta, steps, maxima)


if __name__ == "__main__":
    unittest.main()
