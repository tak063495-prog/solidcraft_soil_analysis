"""Restart a Tri6 history and try alternate increments without committing trial states."""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
import plane
from plane import CE, NoReturn, require


class Continuation(plane.Plane):
    backtracks = 12

    def direction(self, D, res):
        n = len(D)
        C = sparse.bsr_matrix(
            (D * self.w[:, :, None], np.arange(n), np.arange(n + 1)),
            shape=(3 * n, 3 * n),
        )
        k = (self.BT @ (C @ self.B)).tocsc()
        for pivot in (0.05, 1.0):
            try:
                lu = splu(
                    k,
                    permc_spec="MMD_AT_PLUS_A",
                    diag_pivot_thresh=pivot,
                    options={"SymmetricMode": True},
                )
                d = lu.solve(-res)
                for _ in range(3):
                    error = k @ d + res
                    if np.linalg.norm(error) <= 1e-7 * np.linalg.norm(res):
                        return d
                    d -= lu.solve(error)
            except RuntimeError:
                pass
        raise NoReturn("singular direction")

    def stage(self, v, prior, load, F, alpha, tangent):
        st = (self.B @ v).reshape(-1, 3)
        trial = prior + st @ CE.T
        # A tensile trial with no possible zero-dilation return can occur
        # during Newton iteration. Use the apex only to find a direction.
        # Every accepted increment must pass the original unsmoothed map.
        cutoff = -10 / plane.TAN
        tr = trial[:, 0] + trial[:, 1] + trial[:, 3]
        bad = tr < 3 * cutoff - 1e-9
        if bad.any():
            shifted = trial.copy()
            shifted[bad] = 0
        else:
            shifted = trial
        sig, D, _plastic = plane.return_map(shifted, F, tangent=tangent)
        if bad.any():
            sig[bad] = [cutoff, cutoff, 0, cutoff]
            if tangent:
                D[bad] = 0.0
        if alpha > 0:
            sig = (1 - alpha) * sig + alpha * trial
            if tangent:
                D = (1 - alpha) * D + alpha * CE[:3]
        res = self.BT @ (self.w * sig[:, :3]).ravel() - load * self.load
        return np.linalg.norm(res) / self.norm, res, D, bad.sum()

    def iterate(self, seed, s, p, F, alphas, limit):
        v = seed.copy()
        for alpha in alphas:
            best = np.inf
            stale = 0
            for j in range(limit):
                gap, res, D, bad = self.stage(v, s, p, F, alpha, True)
                if gap < (2e-8 if alpha else 7e-10):
                    if bad and not alpha:
                        return
                    break
                if gap < best * 0.9:
                    stale = 0
                    best = gap
                else:
                    stale += 1
                if stale >= 13:
                    return
                try:
                    du = self.direction(D, res)
                except NoReturn:
                    return
                self.iterations += 1
                for b in range(self.backtracks):
                    w = v + du / 2**b
                    try:
                        nxt = self.stage(w, s, p, F, alpha, False)[0]
                    except NoReturn:
                        continue
                    if nxt < gap * (1 - 1e-4 / 2**b) or (
                        b == 0 and stale < 6 and nxt < gap * 8
                    ):
                        v = w
                        break
                else:
                    return
            else:
                return
        return v, j

    def newton(self, seed, s, p, F, alphas, limit):
        result = self.iterate(seed, s, p, F, alphas, limit)
        if result is None:
            return
        v, j = result
        try:
            actual = self.evaluate(v, s, p, F, False)
        except NoReturn:
            return
        if actual[0] < 1.0e-9:
            return v, actual, j

    def prefix(self, path, count, F):
        s = np.zeros((len(self.w), 4))
        u = np.zeros(len(self.load))
        data = []
        history = []
        if count:
            with np.load(path, allow_pickle=False) as a:
                for key in ("coords", "cells", "free", "ids", "load"):
                    np.testing.assert_array_equal(getattr(self, key), a[key])
                rows = a["progress"][:count]
                require(
                    len(rows) == count
                    and np.all(np.diff(rows[:, 0], prepend=0) > 0)
                    and rows[-1, 0] < 1,
                    "bad prefix",
                )
                for row, next_u in zip(rows, a["u"][:count], strict=True):
                    gap, _, s, _, _, _ = self.evaluate(next_u - u, s, row[0], F, False)
                    require(gap < 1e-9 and row[1] < 1e-9, "unbalanced prefix")
                    u = next_u
                    data.append(row.tolist())
                    history.append(u)
        return data, history, u, s

    def path_metadata(self, rows):
        return {}

    def run(self, opt):
        start = time.monotonic()
        self.iterations = 0
        F = opt.factor
        data, history, u, s = self.prefix(opt.prefix, opt.keep, F)
        p = data[-1][0] if data else 0.0

        def predictor():
            if not data:
                return np.zeros_like(u)
            if len(data) == 1:
                return u / p
            return (u - history[-2]) / (p - data[-2][0])

        pred = predictor()
        h = 1 / opt.steps

        def save():
            np.savez_compressed(
                opt.out,
                coords=self.coords,
                cells=self.cells,
                free=self.free,
                load=self.load,
                u=np.array(history).reshape(-1, len(u)),
                progress=np.array(data).reshape(-1, 5),
                stress=s,
                ids=self.ids,
                factor=F,
                diagonal=self.diagonal,
                midpoints=opt.midpoints,
                **self.path_metadata(data),
            )

        print("begin", len(history), p, F, flush=True)
        while p < 1.0 and self.iterations < opt.budget:
            t = min(p + h, 1.0)
            v = pred * (t - p)
            if opt.mode == "direct":
                choices = [(v, [0.0])]
            elif opt.mode == "damped":
                choices = [(v, [0.08, 0.02, 0.004, 0.0005, 0.0])]
            else:
                choices = (
                    [(v, [0.0]), (v, [0.04, 0.006, 0.0])]
                    if h >= 1 / 1024
                    else [(v, [0.0])]
                )
            for guess, alphas in choices:
                trial = self.newton(guess, s, t, F, alphas, opt.limit)
                if trial is not None:
                    break
            if trial is None:
                print("cut", p, t, self.iterations, flush=True)
                h /= 2
                if h < 1 / opt.minimum:
                    break
                continue
            dv, (gap, _, _stress, _, count, strain), j = trial
            # A second check uses precisely the cumulative values that the
            # Rust replay will receive. No failed attempt advances s or u.
            nxt = u + dv
            test = self.evaluate(nxt - u, s, t, F, False)
            require(test[0] < 1e-9, "roundoff in total displacement")
            s = test[2]
            pred = dv / (t - p)
            u = nxt
            p = t
            history.append(u)
            data.append([p, test[0], count, test[5], j])
            print(
                "accepted",
                len(history),
                p,
                gap,
                self.iterations,
                strain,
                round(time.monotonic() - start, 1),
                flush=True,
            )
            if len(data) % 8 == 0:
                save()
            h = min(h * opt.growth, 1 / opt.steps)
        save()
        print("end", p, self.iterations, flush=True)
        return p


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--prefix", type=Path)
    cli.add_argument("--keep", type=int, default=0)
    cli.add_argument("--n", type=int, default=4)
    cli.add_argument(
        "--diagonal",
        choices=("original", "reverse", "short", "staggered", "delaunay", "quarter"),
        default="original",
    )
    cli.add_argument("--order", type=int, choices=[2, 5], default=2)
    cli.add_argument("--midpoints", action="store_true")
    cli.add_argument("--factor", type=float, default=1.35)
    cli.add_argument("--steps", type=int, default=16)
    cli.add_argument("--minimum", type=int, default=65536)
    cli.add_argument("--growth", type=float, default=2)
    cli.add_argument("--mode", choices=["direct", "damped", "both"], default="direct")
    cli.add_argument("--budget", type=int, default=1600)
    cli.add_argument("--limit", type=int, default=32)
    opt = cli.parse_args()
    if (
        opt.out.exists()
        or (opt.keep and not opt.prefix)
        or not 1 <= opt.steps <= opt.minimum
        or opt.factor <= 0
        or not 1 <= opt.growth <= 2
    ):
        cli.error("invalid path or parameters")
    if opt.midpoints and (opt.order != 2 or opt.keep):
        cli.error("start a new midpoint path")
    if (
        Continuation(
            opt.n, "midpoints" if opt.midpoints else opt.order, diagonal=opt.diagonal
        ).run(opt)
        != 1
    ):
        raise SystemExit("incomplete path")
