"""Solve the last step with gravity unknown and a prescribed local yield margin."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from sensitivity import F, Probe, load, plane, probe, require, write, yield_margin


def direction(g, weights, keep):
    require(np.all(np.isfinite(g)) and abs(g[-1]) > 1.0e-12, "singular control")
    w = np.zeros(len(g))
    for j, val in weights.items():
        idx = int(j) - keep - 1
        require(0 <= idx < len(g) - 1 and np.isfinite(val), "bad load index")
        w[idx] = val
    w[-1] = -g @ w / g[-1]
    return w


def pinned(m, state, p, v, site, *, margin=1.0e-7, limit=24):
    block = m.B[3 * site : 3 * site + 3]
    prior = state.stress

    def free(v):
        return prior[site] + plane.CE @ (block @ v)

    def value(v):
        return yield_margin(free(v)[None])[0] - margin

    for it in range(limit):
        gap, r, D, bad = m.stage(v, prior, p, F, 0.0, True)
        f = value(v)
        if gap < 3e-10 and not bad and abs(f) < 1.0e-8:
            if not state.load < p <= 1:
                return None
            return probe(m, state, p, v)
        point = free(v)
        h = 1.0e-10
        # The extra scalar equation is differentiated for this trial only.
        g = (
            yield_margin(point + h * plane.CE.T) - yield_margin(point - h * plane.CE.T)
        ) / (2 * h)
        try:
            a, b = m.direction(D, np.column_stack([r, -m.load])).T
        except plane.NoReturn:
            return
        row = g @ block
        if abs(row @ b) < 1.0e-9:
            return
        dp = (-f - row @ a) / (row @ b)
        dv = a + dp * b
        if p < 1.0 <= p + dp:
            end = probe(m, state, 1.0, v + (1.0 - p) * dv / dp, 16)
            if end is not None:
                return end
        m.iterations += 1
        for k in range(9):
            step = 2.0**-k
            q = p + step * dp
            if not state.load < q < 1.002:
                continue
            y = v + step * dv
            new = m.stage(y, prior, q, F, 0.0, False)[0]
            if new + abs(value(y)) / 100 < max(2e-10, gap + abs(f) / 100) * (
                6 if k == 0 and it < 6 else 1
            ):
                v, p = y, q
                break
        else:
            return


def adjust(m, base, u, q, du, dq, site, *, lock=None):
    v = u + np.einsum("ijk,k->ij", du, dq)
    pred = q + dq
    delta = np.diff(pred, prepend=base.load)
    if (
        not np.all(np.isfinite(pred))
        or np.min(delta) <= 0
        or np.max(delta[:-1]) > 1 / 16
        or pred[-2] >= 1
    ):
        return None, -1
    for i in range(len(q) - 1):
        if lock is not None and i == len(q) - 2:
            new = pinned(m, base, pred[i], v[i] - base.hist[-1], lock, limit=18)
            if (
                new is None
                or new.load >= min(pred[-1], 1)
                or new.load - base.load > 1 / 16
            ):
                return None, i
            base = new
            continue
        new = probe(m, base, pred[i], v[i] - base.hist[-1], 18)
        if new is None:
            new = probe(
                m, base, pred[i], u[i] - u[i - 1] if i > 0 else u[i] - base.hist[-1], 22
            )
        if new is None:
            return None, i
        base = new
    if pred[-1] >= 1 and 1 - base.load <= 1 / 16:
        end = probe(
            m,
            base,
            1.0,
            (v[-1] - base.hist[-1]) * (1 - base.load) / (pred[-1] - base.load),
            24,
        )
        if end is not None:
            return end, len(q) - 1
    out = pinned(m, base, pred[-1], v[-1] - base.hist[-1], site)
    if out is not None and out.load - base.load > 1 / 16:
        return None, len(q) - 1
    return out, len(q) - 1


def sample(opt):
    m = Probe()
    m.iterations = 0
    with np.load(opt.derivative) as d:
        require(
            str(d["sha256"]) == hashlib.sha256(opt.src.read_bytes()).hexdigest()
            and int(d["point"]) == opt.site,
            "different sensitivity source",
        )
        # Either extrapolate the total field, or apply only the local
        # displacement increment correction to the old total field.
        du = d[opt.seed + "_du"]
        g = d["grad"][-1]
        keep = int(d["keep"])
        first = min(int(k) - 1 - keep for k in opt.weights)
        require(first >= 0 and len(g) == len(du), "bad derivative")
        base, q, u = load(m, opt.src, keep + first)
        np.testing.assert_array_equal(q, d["levels"][first:])
    w = direction(g, opt.weights, keep)
    print("tail", w[-1], flush=True)
    opt.out.mkdir()
    best = q[-1]
    for i, h in enumerate(opt.steps):
        node, j = adjust(m, base, u, q, du[first:, :, first:], w[first:] * h, opt.site)
        print(
            "trial",
            i,
            h,
            len(base.rows) + j + 1,
            node.load if node else None,
            m.iterations,
            flush=True,
        )
        if node and node.load > best:
            best = node.load
            write(m, node, opt.out / f"trial-{i}.npz")
            if best == 1.0:
                return
        if m.iterations >= opt.budget:
            break


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for k in ("src", "derivative", "out"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--seed", choices=["total", "increment"], default="total")
    cli.add_argument("--weights", type=json.loads, required=True)
    cli.add_argument("--steps", type=float, nargs="+", required=True)
    cli.add_argument("--site", type=int, default=18716)
    cli.add_argument("--budget", type=int, default=450)
    sample(cli.parse_args())
