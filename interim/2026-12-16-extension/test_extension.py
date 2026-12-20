"""Check the fixed-frame bound and the independent slope replay."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import kernel
import numpy as np
import transport_response as tr
from feedback_857 import PAIRS, records, verified
from patch_dump import PINS, replay

HERE = Path(__file__).resolve().parent


class Direction(unittest.TestCase):
    def test_fixed_axes(self):
        rng = np.random.default_rng(863)
        corners = tr.directions(4 * tr.B // 10, 7 * tr.B // 10)
        for _ in range(16):
            m = rng.integers(-10000, 10001, (3, 2)).astype(object)
            err = rng.integers(0, 4, (3, 2)).astype(object)
            (
                r,
                s,
                _,
            ) = tr.gains(m, err, corners)
            rp, sp, rt, st = tr.frame_gains(m, err, corners)
            for slope in np.linspace(0.4, 0.7, 23):
                a, b = np.array([1, slope]) / np.hypot(1, slope)
                x, y, z = (m + err * rng.uniform(-1, 1, (3, 2))).astype(float)
                n = a * x + b * y + 1.5 * z
                t = a * y - b * x
                for u, v, axis in ((rp, sp, [15, 8]), (rt, st, [-8, 15])):
                    self.assertLessEqual(abs(n @ axis), 17 * u)
                    self.assertLessEqual(abs(t @ axis), 17 * v)
                loss = tr.B // 50
                m0 = tr.perpendicular_sum(
                    np.array([r], object), np.array([s], object), loss
                )[0]
                self.assertGreaterEqual(m0 * m0, (r * tr.B) ** 2 + (s * loss) ** 2)
                self.assertLessEqual(m0, r * tr.B + s * loss)

    def test_tightening(self):
        old = np.arange(1, 26, dtype=object) * 100
        first = np.arange(1, 26, dtype=object)
        op = np.stack([np.eye(25, dtype=object) * tr.B for _ in range(9)])
        op[3:7] //= 10
        op[7:] //= 50
        shift, bound, _ = tr.directional_bound(old, first, op, 1, tr.B // 5)
        self.assertTrue(np.all((shift >= 0) & (shift < tr.B // 5 * old)))
        self.assertTrue(np.all((bound >= first) & (bound < old)))

    def test_incoming(self):
        p, _, head, _, _ = records(863)
        self.assertEqual(head, tr.db.FIXED_862_HASH)
        result = verified(json.loads(p.read_bytes()), 863)
        for side, cap in (("plus", 68033413), ("minus", 68037679)):
            self.assertEqual(result[side]["history_upper"], cap)
            self.assertLess(cap, 10**8)

    def test_864_feedback(self):
        path, _, head, _, _ = records(864)
        self.assertEqual(head, tr.db.FIXED_863_HASH)
        results = verified(json.loads(path.read_bytes()), 864)
        for side, limit in (("plus", 62095813), ("minus", 62099807)):
            self.assertEqual(results[side]["history_upper"], limit)
            self.assertLess(limit, results[side]["sector_history_upper"])
            self.assertTrue(
                all(min(t["refined"]) >= 0 for t in results[side]["feedback"]["terms"])
            )

    def test_signed_patches(self):
        rng = np.random.default_rng(864)
        corners = tr.directions(4 * tr.B // 10, 7 * tr.B // 10)
        for _ in range(5):
            m = rng.integers(-1000, 1000, size=(15, 3, 25, 2)).astype(object)
            pad = rng.integers(0, 5, size=m.shape).astype(object)
            r, s, _ = np.asarray(
                [
                    [tr.gains(row[:, k], e[:, k], corners) for k in range(25)]
                    for row, e in zip(m, pad, strict=True)
                ],
                object,
            ).transpose(2, 0, 1)
            loss = tr.B // 60
            matrix, error = tr.sr.linear_part(m, pad, corners, r, s, loss)
            center = matrix.reshape(15, 25, 2, 2).astype(float) / (2 * tr.B**2)
            for slope in (0.4, 0.54, 0.7):
                a = np.asarray([1.0, slope]) / np.hypot(1, slope)
                b = np.array([-a[1], a[0]])
                mm = (m + pad * rng.uniform(-1, 1, m.shape)).astype(float)
                row = np.einsum("i,pijk->pjk", a, mm[:, :2]) + 1.5 * mm[:, 2]
                t = np.einsum("i,pijk->pjk", b, mm[:, :2])
                du = (
                    np.einsum("i,pjk->pjik", a, row)
                    + np.einsum("i,pjk->pjik", b, t) * loss / tr.B
                )
                self.assertTrue(
                    np.all(
                        np.linalg.norm(du - center, ord=2, axis=(2, 3))
                        <= error.astype(float) / tr.B
                    )
                )
        q = np.full((4, 3, 15), 100, object)
        err = np.ones(15, dtype=object)
        self.assertFalse(tr.sr.definite(q, err))
        q[-1, 1] = 180
        self.assertTrue(tr.sr.definite(q, err))

    def test_verified_schedule(self):
        from publish_extension import summary

        rows, slope = summary()
        self.assertEqual(slope["rust"]["increments"], 68)
        self.assertEqual(slope["rust"]["progress"], 0.9992311270654065)
        self.assertEqual(
            rows[:2],
            [
                (862, "plus", 81144102, 86120239, 964262859, 1577592),
                (862, "minus", 81148908, 86125192, 964262739, 1577672),
            ],
        )
        self.assertEqual(rows[2][3], 73388015)
        self.assertEqual(rows[3][3], 73390935)

    def test_865_incoming(self):
        p, _, head, _, _ = records(865)
        self.assertEqual(head, tr.db.FIXED_864_HASH)
        results = verified(json.loads(p.read_bytes()), 865)
        self.assertEqual(results["plus"]["history_upper"], 64707104)
        self.assertEqual(results["minus"]["history_upper"], 64711237)
        with self.assertRaises(ValueError):
            records(max(PAIRS) + 1)

    def test_failed_comparison_is_retained(self):
        from publish_extension import read

        slip = read(HERE / "slip.json")
        self.assertEqual(slip["last"], 864)
        (failed,) = slip["failures"]
        self.assertEqual(
            failed,
            {
                "side": "minus",
                "metric": "field",
                "step": 864,
                "path": "p8",
                "lower_ppb": 1091210,
                "upper_ppb": 1151549,
                "status": "exceeds",
            },
        )
        negative = slip["sides"]["minus"]
        self.assertIn(864, negative["p8"]["exceeds"]["field"])
        for k in ["4", "5", "6"]:
            self.assertEqual(negative[k]["endpoints"][-1]["field"]["status"], "below")

    def test_bad_moments(self):
        with TemporaryDirectory() as d:
            folder = Path(d)
            f = folder / "ep862plus.depth-9.json"
            f.write_bytes(b'{"inputs":"wrong"}')
            kwargs = {
                "folder": folder,
                "step": 862,
                "side": "plus",
                "gram": True,
                "indices": [[1]],
                "extended": True,
            }
            with self.assertRaisesRegex(ValueError, "unverified"):
                replay(None, [1], 9, 14, **kwargs)
            key = (862, "plus", 9)
            with (
                patch.dict(PINS, {key: hashlib.sha256(f.read_bytes()).hexdigest()}),
                self.assertRaisesRegex(ValueError, "different patch input"),
            ):
                replay(None, [1], 9, 14, **kwargs)
        self.assertEqual(kernel.EXECUTOR, tr.c.EXTENDED)
