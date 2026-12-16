"""Locate a switching surface and solve for gravity as an auxiliary unknown on it."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from diagnose import F, determinant_sign, initial, plane, probe, require
from search import write


def lu(m, v, s, p):
    gap, _, _, D, _, _ = m.evaluate(v, s, p, F, True)
    require(gap < 1e-9, "not an equilibrium")
    l = m.stiffness(D)
    return D, l.solve(m.load), determinant_sign(l)


def orient(m, A, D, d):
    diff = A - D
    j = int(np.linalg.norm(diff, axis=(1, 2)).argmax())
    _, w, b = np.linalg.svd(diff[j])
    row = m.B[3 * j : 3 * j + 3].T @ b[0]
    if row @ d < 0:
        row = -row
    return row, j, w


def controlled(m, stress, v, p, row, tau, x, t):
    for j in range(18):
        g, r, D, bad = m.stage(x, stress, t, F, 0.0, True)
        e = tau - row @ (x - v)
        if g < 1e-10 and abs(e) < 1e-11 and not bad:
            return x, t
        try:
            a, b = m.direction(D, np.column_stack([r, -m.load])).T
        except plane.NoReturn:
            return
        den = row @ b
        if abs(den) < 1e-12:
            return
        dp = (e - row @ a) / den
        dx = a + dp * b
        m.iterations += 1
        for k in range(9):
            q = t + dp * 2.0**-k
            if not 0.94 < q < 1.01:
                continue
            y = x + dx * 2.0**-k
            val = m.stage(y, stress, q, F, 0.0, False)[0]
            if val < g or (k == 0 and j < 5 and val < 8 * g):
                x, t = y, q
                break
        else:
            return


def track(m, base, v, p, args, trail):
    s = base.stress
    D, d, sgn = lu(m, v, s, p)
    forward = d.copy()
    axis = None
    best = p
    previous = sgn
    for n in range(args.count):
        if m.iterations >= args.budget:
            break
        if axis is None:
            A = m.stage(v + forward * args.test, s, p, F, 0.0, True)[2]
            axis, k, w = orient(m, A, D, forward)
            target = args.first
            print("control", k, w, axis @ forward, p, flush=True)
        if abs(axis @ d) < 1e-15:
            break
        scale = target / (axis @ d)
        result = controlled(m, s, v, p, axis, target, v + scale * d, p + scale)
        if result is None:
            target *= 0.5
            print("cut", n, p, target, m.iterations, flush=True)
            if target < args.minimum:
                break
            continue
        x, t = result
        if t >= 1.0:
            out = probe(m, base, 1.0, v + (x - v) * ((1.0 - p) / (t - p)))
            if out is not None:
                write(m, out, args.out)
                print("full", m.iterations)
                return
            target *= 0.5
            if target < args.minimum:
                break
            continue
        D1, d1, sign = lu(m, x, s, t)
        trail.append(
            {
                "load": float(t),
                "iteration": n,
                "det_sign": int(sign),
                "strain": float(target),
                "control": int(k),
                "norm": float(np.linalg.norm(x - v)),
            }
        )
        print(
            "arc", n, t, target, sign, np.linalg.norm(x - v), m.iterations, flush=True
        )
        if t > best:
            best = t
            np.savez_compressed(args.out.with_suffix(".trial.npz"), v=x, q=t)
        if t < base.load - 0.001:
            break
        forward = d1 * (sgn * sign)
        if args.change and sign != previous and n > 0:
            axis, k, w = orient(m, D1, D, forward)
            print("switch", k, w, axis @ forward, flush=True)
        previous = sign
        v, p, D, d = x, t, D1, d1
        target = min(args.cap, target * 1.6)
    print("partial", best)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("src", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--test", type=float, default=1.0e-8)
    cli.add_argument("--first", type=float, default=1.0e-6)
    cli.add_argument("--cap", type=float, default=0.0006)
    cli.add_argument("--minimum", type=float, default=1.0e-10)
    cli.add_argument("--count", type=int, default=130)
    cli.add_argument("--budget", type=int, default=460)
    cli.add_argument("--change", action="store_true")
    a = cli.parse_args()
    from original_tri6 import model

    m = model("2")
    m.iterations = 0
    with np.load(a.src) as f:
        keep = len(f["u"]) - 1
        v = f["u"][-1] - f["u"][-2]
        p = float(f["progress"][-1, 0])
    base = initial(m, a.src, [keep])[keep]
    trail = []
    require(not a.out.exists(), "existing output")
    track(m, base, v, p, a, trail)
    with a.out.with_suffix(".json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(
            {
                "sha256": hashlib.sha256(a.src.read_bytes()).hexdigest(),
                "start": p,
                "auxiliary": trail,
                "full_candidate": a.out.exists(),
            },
            f,
            indent=2,
            allow_nan=False,
        )
        f.write("\n")
