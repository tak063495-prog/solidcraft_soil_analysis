"""Numerical controls and independent checks of retained enclosure rows."""

import argparse
from copy import deepcopy
import json
import math
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from trace_bound import enclosure, transfer

HERE = Path(__file__).resolve().parent


class Controls(unittest.TestCase):
    def test_mixed_projection_bound(self):
        from nominal import project_coeff

        rng = np.random.default_rng(3864)
        z = rng.normal(size=(2048, 15, 2))
        z[:1024, :, 0] += 4.0
        radii = np.linalg.norm(z, axis=2) * rng.uniform(0.9, 1.1, size=z.shape[:2])
        values, loose, _ = project_coeff(z, radii)
        v, bound, mixed = project_coeff(z, radii, hinge=True)
        np.testing.assert_array_equal(v, values)
        self.assertTrue(np.all(bound <= loose))
        self.assertGreater(np.sum(mixed & (bound < loose)), 100)
        for _ in range(20):
            w = rng.dirichlet(np.ones(15) * 0.4, len(z))
            mean = (w[:, :, None] * z).sum(1)
            limit = (w * radii).sum(1)
            norm = np.linalg.norm(mean, axis=1)
            actual = -mean * np.maximum(1 - limit / norm, 0)[:, None]
            approx = (w[:, :, None] * v).sum(1)
            self.assertTrue(
                np.all(np.linalg.norm(approx - actual, axis=1) <= bound + 1e-12)
            )

    def test_outside_never_extends_the_prefix(self):
        data = json.loads((HERE / "plus-channels-probe.json").read_text())
        row = data["steps"][-1]
        row.update(shift_m=1.2e-8, included=False)
        data.update(check_outside=True, consecutive=row["step"] - 1)
        residual = (row["action_m"] + row["nominal_error_m"]) * (1 + 1e-9) + row[
            "guard_m"
        ]
        result = enclosure(
            row["left"],
            row["right"],
            row["coupled"],
            data["lip"],
            residual,
            data["elastic_inverse_defect"],
            row["shift_m"] + 1e-8,
            row["previous_history"],
        )
        row.update(result)
        row["included"] = False
        row["lower_nm"] = (
            max(0.0, row["shift_m"] * (1 - 3e-10) - row["local_radius_m"]) * 1e9
        )
        row["image_nm"] = (row["shift_m"] + row["local_radius_m"]) * 1e9
        self.assertEqual(audit(data), 833)
        for key, value in (("included", True), ("lower_nm", row["lower_nm"] + 0.1)):
            broken = deepcopy(data)
            broken["steps"][-1][key] = value
            with self.assertRaises(ValueError):
                audit(broken)

    def test_squared_history_estimate(self):
        # Two physically closed states with independent slip, normal gap and
        # inherited history. Include stick/stick, slip/slip and both crossings.
        rng = np.random.default_rng(20261212)
        shape = (2, 4096)
        for kt, km in [(1.0, 0.0), (1.0, 0.1), (2.0, 3.0), (1.0, 8.0)]:
            slip = rng.normal(size=(*shape, 2))
            gap = rng.random(shape)
            old = rng.normal(size=(*shape, 2))
            trial = kt * slip + old
            radius = km * gap
            norm = np.linalg.norm(trial, axis=-1)
            projected = trial * np.minimum(1.0, radius / norm)[..., None]
            new = projected - kt * slip
            if (kt, km) == (2.0, 3.0):
                stick = norm < radius
                self.assertEqual(
                    set(map(tuple, stick.T)),
                    {(True, True), (True, False), (False, True), (False, False)},
                )

            def square(a):
                return ((a[0] - a[1]) ** 2).sum(axis=1)

            rhs = square(old) + (km**2 + kt**2) * (
                square(slip) + (gap[0] - gap[1]) ** 2
            )
            self.assertTrue(np.all(square(new) <= rhs + 1e-12))
            sharper = (
                square(old)
                + (kt * np.sqrt(square(slip)) + km * abs(gap[0] - gap[1])) ** 2
            )
            self.assertTrue(np.all(square(new) <= sharper + 1e-12))
            self.assertTrue(np.all(sharper <= rhs + 1e-12))

    def test_coupled_norm_with_shared_nodes(self):
        # Integrate a tiny model independently with the exact degree-eight
        # Bernstein product formula, then use singular values on trace spaces.
        from nominal import mass

        rng = np.random.default_rng(441)
        n = 99
        A = rng.normal(size=(n, n)) * 0.01
        ids = [
            (np.arange(15), np.arange(15, 30)),
            (np.arange(3, 18), np.arange(18, 33)),
        ]
        blocks = []
        mesh = []
        D = []
        Dt = []
        for i, (a, b) in enumerate(ids):
            blocks.append((slice(i, i + 1), None, (a, b)))
            coeff = rng.normal(size=(15, 15))
            area = float(rng.random())
            mesh.append((None, coeff, None, None, np.array([area]), None))
            root = np.linalg.cholesky(area * mass()).T
            for axis in range(3):
                jump = np.eye(n)[3 * b + axis] - np.eye(n)[3 * a + axis]
                matrix = root @ coeff @ jump
                D.append(matrix)
                if axis < 2:
                    Dt.append(matrix)
        ctx = SimpleNamespace(
            A=A, ix=np.arange(n), red=SimpleNamespace(blocks=blocks), mesh=mesh
        )
        self.assertEqual(transfer(ctx, np.zeros(2, bool)), (0.0, 0.0, 0.0))
        bounds = transfer(ctx, np.ones(2, bool))
        left = A @ np.vstack(Dt).T
        right = np.vstack(D)
        for a, bound in zip([left, right, right @ left], bounds, strict=True):
            self.assertLessEqual(np.linalg.norm(a, ord=2), bound)

        ctx.kt, ctx.kn, ctx.mu = 2.0, 10.0, 0.3
        new, channels = transfer(ctx, np.ones(2, bool), split=True)
        self.assertEqual(channels["full"], bounds[2])
        self.assertLessEqual(new[2], bounds[2])
        t = np.vstack(Dt) @ left
        normal = np.vstack(D[2::3]) @ left
        self.assertLessEqual(np.linalg.norm(t, ord=2), channels["tangential"])
        self.assertLessEqual(np.linalg.norm(normal, ord=2), channels["normal"])
        x = rng.normal(size=(left.shape[1], 500))
        y = (
            2 * np.linalg.norm(t @ x, axis=0) + 3 * np.linalg.norm(normal @ x, axis=0)
        ) / math.hypot(2, 3)
        self.assertTrue(np.all(y <= new[2] * np.linalg.norm(x, axis=0)))

    def test_enclosure_rejects_equality_and_loss_of_contraction(self):
        self.assertFalse(enclosure(0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0)["included"])
        self.assertFalse(enclosure(1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0)["included"])
        self.assertFalse(enclosure(2.0, 3.0, 0.5, 1.0, 0.0, 0.2, 1.0, 0.0)["included"])
        self.assertTrue(
            enclosure(0.1, 0.2, 0.01, 1.0, 0.05, 0.1, 1.0, 0.01)["included"]
        )

    def test_expanded_records(self):
        for sign in ("plus", "minus"):
            data = json.loads((HERE / (sign + "-expanded.json")).read_text())
            self.assertEqual(data["sign"], sign)
            self.assertIsNone(data["full_history_relative_upper"])
            self.assertEqual(data["consecutive"], 838)
            self.assertGreater(
                data["mesh"]["refined_patches"], data["mesh"]["previous_patches"]
            )
            history = 0.0
            for j, row in enumerate(data["steps"], 830 if sign == "plus" else 829):
                self.assertEqual(row["step"], j)
                self.assertEqual(row["unresolved"], 0)
                self.assertAlmostEqual(row["history_nm"], history * 1e9, places=11)
                eta = (row["action_nm"] + row["nominal_error_nm"] + history * 1e9) * (
                    1 + 1e-9
                ) + row["guard_nm"]
                q = row["contraction"]
                shift = row["shift_nm"]
                image = shift + eta + (10 - shift) * q
                self.assertAlmostEqual(row["image_nm"], image, places=11)
                self.assertEqual(row["included"], image < 10 and q < 1)
                if row["included"]:
                    self.assertAlmostEqual(
                        row["radius_m"] * 1e9, eta / (1 - q) * (1 + 1e-12), places=11
                    )
                    history += row["history_increment_m"]
                else:
                    self.assertEqual(row["step"], 839)
            self.assertEqual(data["steps"][-1]["step"], 839)

    def test_record_mutations(self):
        data = json.loads((HERE / "plus-probe.json").read_text())
        self.assertEqual(audit(data), 834)
        for key, value in [
            ("previous_history", 2.0),
            ("included", 1),
            ("unresolved", 1),
            ("image_nm", 1e9),
            ("shift_m", -1.0),
            ("jump_bound", 0.0),
            ("history_bound", float("nan")),
            ("included", False),
        ]:
            broken = deepcopy(data)
            broken["steps"][-1][key] = value
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                audit(broken)

    def test_channel_record(self):
        data = json.loads((HERE / "plus-channels-probe.json").read_text())
        self.assertEqual(audit(data), 834)
        self.assertLess(
            data["steps"][-1]["coupled"], data["steps"][-1]["channels"]["full"]
        )
        for key in ("normal", "tangential"):
            broken = deepcopy(data)
            broken["steps"][-1]["channels"][key] *= 0.5
            with self.assertRaises(ValueError):
                audit(broken)
        data["split"] = False
        with self.assertRaises(ValueError):
            audit(data)


def audit(data):
    """Check inequalities directly, without using the solver's quadratic root."""
    if data["full_history_relative_upper"] is not None or (
        data["total"],
        data["threshold"],
    ) != (4156, 0.001):
        raise ValueError("scope changed")
    if data["sign"] not in ("plus", "minus"):
        raise ValueError("unknown side")
    start = 830 if data["sign"] == "plus" else 829
    base = data["elastic_inverse_defect"]
    L = data["lip"]
    if not (
        0 <= base < 1
        and L > 0
        and math.isfinite(L)
        and data["start"] == start
        and data["steps"]
        and 834 <= data["stop"] <= 860
    ):
        raise ValueError("invalid parameters")
    split = data.get("split", False)
    if type(split) is not bool:
        raise ValueError("invalid channel mode")
    if split:
        kt, km = data["kt"], data["km"]
        if not (
            kt > 0
            and km >= 0
            and math.isclose(L, math.hypot(kt, km) * (1 + 1e-9), rel_tol=1e-13)
        ):
            raise ValueError("incorrect channel scales")
    history = 0.0
    last = start - 1
    for i, r in enumerate(data["steps"]):
        if r["step"] != last + 1 or type(r["included"]) is not bool:
            raise ValueError("unordered or invalid steps")
        if not r["included"]:
            if i != len(data["steps"]) - 1:
                raise ValueError("continued past failure")
            if "reason" in r:
                reason = r["reason"]
                if reason == "center outside ball" and r["shift_m"] >= 1e-8:
                    break
                if reason == "open or unresolved substeps" and r["unresolved"] > 0:
                    break
                if reason == "contraction" and (r["loop"] >= 1 or r["small_gain"] >= 1):
                    break
                raise ValueError("unsupported stop")
        a, b, c = r["left"], r["right"], r["coupled"]
        if split != ("channels" in r):
            raise ValueError("channel mode mismatch")
        if split:
            channels = r["channels"]
            if set(channels) != {"tangential", "normal", "full"} or not all(
                math.isfinite(x) and x >= 0 for x in channels.values()
            ):
                raise ValueError("invalid channel coefficients")
            alt = (
                (kt * channels["tangential"] + km * channels["normal"])
                / math.hypot(kt, km)
                * (1 + 1e-12)
            )
            if not math.isclose(c, min(alt, channels["full"]), rel_tol=1e-13):
                raise ValueError("incorrect coupled bound")
        if not math.isclose(r["loop"], c * L, rel_tol=1e-13) or not math.isclose(
            r["small_gain"], a * b * base * L + c * L * (1 - base), rel_tol=1e-13
        ):
            raise ValueError("invalid feedback")
        residual = (r["action_m"] + r["nominal_error_m"]) * (1 + 1e-9) + r["guard_m"]
        radius = r["local_radius_m"]
        jump = r["jump_bound"]
        bound = r["history_bound"]
        available = 1e-8 - r["shift_m"]
        outside = available <= 0
        if outside:
            lower = max(0.0, r["shift_m"] * (1 - 3e-10) - radius) * 1e9
            if (
                data.get("check_outside") is not True
                or r["included"]
                or not math.isclose(r.get("lower_nm", -1), lower, rel_tol=1e-13)
            ):
                raise ValueError("invalid outside diagnostic")
            available = 1e-8 + r["shift_m"]
        elif "lower_nm" in r:
            raise ValueError("unexpected outside estimate")
        if not all(
            math.isfinite(x) and x >= 0
            for x in [a, b, c, residual, radius, jump, bound, available, r["shift_m"]]
        ):
            raise ValueError("non-finite or negative bound")
        if r["unresolved"] != 0 or history != r["previous_history"]:
            raise ValueError("history mismatch")
        if not (c * L < 1 and (1 - base) * (1 - c * L) > a * b * base * L):
            raise ValueError("loss of contraction")
        if not math.hypot(history, L * jump) <= bound:
            raise ValueError("history bound")
        alpha = residual + base * available
        if not (alpha + a * bound <= radius and b * alpha + c * bound <= jump) or r[
            "included"
        ] != (not outside and radius < available):
            raise ValueError("inclusion inequality")
        if not math.isclose(
            r["image_nm"], (r["shift_m"] + radius) * 1e9, rel_tol=1e-13
        ):
            raise ValueError("radius units")
        if not r["included"]:
            break
        history = bound
        last += 1
    if (
        data["consecutive"] != last
        or data["steps"][-1]["step"] > data["stop"]
        or (last < data["stop"] and data["steps"][-1]["included"])
    ):
        raise ValueError("wrong endpoint")
    return last


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("records", type=Path, nargs="*")
    args = cli.parse_args()
    outcome = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromTestCase(Controls)
    )
    if not outcome.wasSuccessful():
        raise SystemExit(1)
    for path in args.records:
        record = json.loads(path.read_text())
        print(path, audit(record))
