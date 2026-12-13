"""Check every support inequality, reference binding, and conclusion independently."""

import argparse
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import unittest

import numpy as np
from directional import signed_bounds, jump_action, run, guard_gain
from verify_trace import audit


HERE = Path(__file__).resolve().parent


def check(report, original, *, follow_local=False):
    if follow_local:
        assert report["force_transfer"] is True
    last = audit(original)
    assert report["prior"] == last and report["sign"] == original["sign"]
    assert report["full_history_relative_upper"] is None
    assert (report["threshold"], report["total"]) == (0.001, 4156)
    L = original["lip"]
    base = original["elastic_inverse_defect"]
    assert (report["lip"], report["base"]) == (L, base)
    previous = 0.0
    extra = report["tail"] if report.get("force_transfer") else []
    consecutive = last
    for row, old in zip(report["rows"], original["steps"] + extra, strict=True):
        assert row["step"] == old["step"] and all(
            type(v) in (int, float) and math.isfinite(v) and v >= 0
            for v in row.values()
        )
        a, b, c, h = [row[k] for k in ("left", "right", "coupled", "history")]
        s, f, action = row["shift_m"], row["signed_center_m"], row["action_m"]
        assert s == old["shift_m"] and action == old["action_m"]
        assert abs(s / (1 + 1e-10) - action) - 1e-22 <= f <= s + action + 1e-22
        final = row["step"] > last
        domain = 1e-8 + s if final else 1e-8 - s
        assert row["domain_m"] == domain
        assert math.isclose(
            row["small_gain"], base * a * b * L + (1 - base) * c * L, rel_tol=1e-13
        )
        assert row["small_gain"] < 1 and c * L < 1
        eps = row["remainder_m"]
        assert math.isclose(
            eps,
            base * domain
            + old["guard_m"]
            + 1e-9 * action
            + (1 + 1e-9) * old["nominal_error_m"],
            rel_tol=1e-13,
        )
        assert row["action_jump"] <= b * action * (1 + 1e-14)
        error = b * eps
        if report.get("force_transfer"):
            assert report["force_transfer"] is True and report["inverse_frobenius"] > 0
            g = row["force_displacement_m"]
            assert 0 < g <= old["guard_m"] and 0 <= row["force_gain"] <= b
            assert math.isclose(
                g, row["force_guard_kn"] * report["inverse_frobenius"], rel_tol=1e-14
            )
            actual = row["force_gain"] * g + b * (eps - g)
            error = row["jump_remainder"]
            assert actual <= error <= b * eps * (1 + 2e-12)
            assert math.isclose(error, actual * (1 + 1e-12), rel_tol=1e-14)
        assert row["jump"] >= row["action_jump"] + error + c * h
        assert h >= math.hypot(previous, L * row["jump"])
        assert action + eps + a * h <= row["local_radius_m"] < domain
        if not final or (s >= 1e-8 and row["step"] == last + 1):
            for key in ("left", "right", "coupled", "active"):
                assert math.isclose(row[key], old[key], rel_tol=1e-12)
            assert h <= old["history_bound"] * (1 + 1e-12)
        previous = h
        support = row["support"]
        assert 0 <= support <= a
        radial = support * h
        assert math.isclose(
            row["lower_nm"],
            max(0.0, f * (1 - 2e-10) - radial - eps) * 1e9,
            rel_tol=1e-12,
        )
        assert math.isclose(
            row["upper_nm"],
            (math.sqrt(f * f + 2 * f * radial + (a * h) ** 2) * (1 + 2e-10) + eps)
            * 1e9,
            rel_tol=1e-12,
        )
        if final:
            assert row["moment_support"] <= support
            if not follow_local:
                assert row["step"] == consecutive + 1
            if row["step"] == consecutive + 1 and row["upper_nm"] < 10:
                consecutive += 1
            if s >= 1e-8 and row["step"] == last + 1:
                assert math.isclose(
                    row["previous_history_lower_nm"],
                    max(0.0, f * (1 - 2e-10) - support * old["history_bound"] - eps)
                    * 1e9,
                    rel_tol=1e-12,
                )
    end = report["rows"][-1]
    assert end["step"] == last + 1 + len(extra) <= original["stop"]
    if follow_local:
        assert end["step"] == original["stop"] and consecutive == report["consecutive"]
        assert [r["step"] for r in report["rows"]] == list(range(original["start"],original["stop"]+1))
        return consecutive
    if report.get("force_transfer"):
        assert report["consecutive"] == consecutive
        assert end["step"] == original["stop"] or end["upper_nm"] >= 10
    expected = (
        "outside"
        if end["lower_nm"] > 10
        else ("inside" if end["upper_nm"] < 10 else "unresolved")
    )
    assert expected == report["verdict"]
    return expected


def load_report(directory, sign, force=False):
    suffix = "force" if force else "signed"
    report = json.loads((directory / f"{sign}-{suffix}.json").read_text())
    assert report.get("force_transfer", False) is force
    path = directory / f"{sign}-hinge.json"
    for key, p in (("record", path), ("cache", path.with_suffix(".npz"))):
        assert hashlib.sha256(p.read_bytes()).hexdigest() == report[f"{key}_sha256"]
    source = json.loads(path.read_text())
    if force:
        with np.load(path.with_suffix(".npz"), allow_pickle=False) as cache:
            n = len(source["steps"])
            for i, row in enumerate(report["tail"], n):
                assert (
                    row["shift_m"] == cache["shifts"][i]
                    and row["nominal_error_m"] == cache["errors"][i]
                )
                assert math.isclose(
                    row["action_m"], np.linalg.norm(cache["actions"][i]), rel_tol=1e-12
                )
                assert row["guard_m"] >= cache["guards"][i] * 1.01
    return report, source


class Controls(unittest.TestCase):
    def test_extended_range_stops_at_first_outside(self):
        data, source = load_report(HERE, "plus-860", True)
        self.assertEqual(source["stop"], 860)
        self.assertEqual(check(data, source), "outside")
        self.assertEqual(data["consecutive"], 851)
        self.assertEqual([r["step"] for r in data["rows"][-2:]], [851, 852])
        self.assertLess(data["rows"][-2]["upper_nm"], 9.78)
        self.assertGreater(data["rows"][-1]["lower_nm"], 21.62)
        data["consecutive"] = 860
        with self.assertRaises(AssertionError):
            check(data, source)

    def test_force_guard_and_prefix_mutations(self):
        data, source = load_report(HERE, "plus-depth6", True)
        self.assertEqual(check(data, source), "inside")
        self.assertEqual(data["consecutive"], 850)
        for key, value in [
            ("force_guard_kn", 0.0),
            ("force_gain", 0.0),
            ("jump_remainder", 0.0),
            ("force_displacement_m", 0.0),
        ]:
            item = deepcopy(data)
            item["rows"][-1][key] = value
            with self.subTest(key=key), self.assertRaises(AssertionError):
                check(item, source)
        data["consecutive"] = 851
        with self.assertRaises(AssertionError):
            check(data, source)

    def test_synthetic_response(self):
        rng = np.random.default_rng(543)
        for _ in range(100):
            A = rng.normal(size=(15, 15))
            ct = rng.normal(size=(6, 15))
            left = np.linalg.norm(A @ ct.T, 2)
            u = rng.normal(size=15) * 8
            estimate = signed_bounds(u, ct, A, 0.3, left, 0.01)
            perturb = rng.normal(size=(6, 400))
            perturb *= 0.3 / np.linalg.norm(perturb, axis=0)
            actual = np.linalg.norm(u[:, None] + A @ ct.T @ perturb, axis=0)
            self.assertLessEqual(estimate["lower_nm"] * 1e-9, actual.min() - 0.01)
            self.assertGreaterEqual(estimate["upper_nm"] * 1e-9, actual.max() + 0.01)

    def test_force_operator(self):
        rng = np.random.default_rng(412)
        for i in range(120):
            A = rng.normal(size=(12, 12))
            C = rng.normal(size=(6, 12))
            b = np.linalg.norm(C, 2)
            bound = guard_gain(A, ([C], [], []), b)
            self.assertLessEqual(bound, b)
            self.assertGreaterEqual(bound * np.linalg.norm(A), np.linalg.norm(C @ A, 2))
            x = rng.normal(size=12)
            self.assertLessEqual(
                np.linalg.norm(C @ A @ x), bound * np.linalg.norm(A) * np.linalg.norm(x)
            )

    def test_action_seminorm(self):
        rng = np.random.default_rng(544)
        for _ in range(60):
            ct, cn = rng.normal(size=(2, 6, 8))
            x = rng.normal(size=8)
            b = np.linalg.norm(np.vstack([ct, cn]), 2)
            bound = jump_action(([ct, cn], [ct], [cn]), x, 2.0, 3.0, b)
            actual = (
                2 * np.linalg.norm(ct @ x) + 3 * np.linalg.norm(cn @ x)
            ) / math.sqrt(13.0)
            self.assertLessEqual(actual, bound)

    def test_refuse_inconsistent_support(self):
        data, original = load_report(HERE, "minus")
        self.assertEqual(check(data, original), "outside")
        for key, value in [
            ("lower_nm", 15.0),
            ("moment_support", 0.01),
            ("support", 0.0),
            ("history", 0.0),
            ("action_jump", 0.01),
            ("domain_m", 1.0),
            ("small_gain", 0.97),
            ("step", 850),
        ]:
            broken = deepcopy(data)
            broken["rows"][-1][key] = value
            with self.subTest(key=key), self.assertRaises(AssertionError):
                check(broken, original)
        data["verdict"] = "inside"
        with self.assertRaises(AssertionError):
            check(data, original)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("--replay", action="store_true")
    cli.add_argument("--force-transfer", action="store_true")
    cli.add_argument(
        "signs", nargs="+", choices=("minus", "plus", "plus-depth6", "plus-860")
    )
    args = cli.parse_args()
    if "plus-860" in args.signs and not args.force_transfer:
        cli.error("plus-860 requires --force-transfer")
    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromTestCase(Controls)
    )
    if not result.wasSuccessful():
        raise SystemExit(1)
    for side in args.signs:
        report, source = load_report(HERE, side, args.force_transfer)
        print(side, check(report, source))
        if args.replay:
            record = HERE / f"{side}-hinge.json"
            rerun = run(record, record.with_suffix(".npz"), force=args.force_transfer)
            rows = rerun.pop("rows")
            saved = report.pop("rows")
            assert rerun == report
            for new, old in zip(rows, saved, strict=True):
                assert new.keys() == old.keys()
                for k in new:
                    assert math.isclose(new[k], old[k], rel_tol=1e-10, abs_tol=1e-24), (
                        side,
                        old["step"],
                        k,
                    )
            print(side, "replayed", len(rows))
