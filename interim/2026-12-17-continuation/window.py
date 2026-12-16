"""Newton correction of a window of gravity steps with free intermediate loads."""

import argparse
from pathlib import Path

import numpy as np
from adjoint import require
from search import State
from sensitivity import F, Probe, load, plane, stress_map, write, yield_margin

SITE = 18716


def correction(m, prior, dv, q, start, target, alpha, hold):
    n = len(q)
    derivatives = []
    stress = prior
    # Column 0 solves for the residual itself. The other columns carry
    # variations in the intermediate and final loads, including history.
    ds = np.zeros((len(stress), 4, n + 1))
    for i in range(n):
        trial = stress + (m.B @ dv[i]).reshape(-1, 3) @ plane.CE.T
        stress, J = stress_map(trial)
        R = m.BT @ (m.w * stress[:, :3]).ravel() - q[i] * m.load
        past = J[:, :3] @ ds[:, :, : i + 2]
        rhs = -m.BT @ (m.w[:, :, None] * past).reshape(-1, i + 2)
        rhs[:, 0] -= R
        rhs[:, i + 1] = m.load
        lu = m.stiffness((J @ plane.CE)[:, :3])
        D = np.zeros((len(m.load), n + 1))
        D[:, : i + 2] = lu.solve(rhs)
        derivatives.append(D)
        dt = ds + plane.CE @ (m.B @ D).reshape(-1, 3, n + 1)
        ds = J @ dt
    k = np.zeros((n + 1, n + 1))
    for a, d in zip(derivatives, dv, strict=True):
        k += a.T @ a / (d @ d)
    gaps = np.diff(q, prepend=start)
    diff = np.diff(np.eye(n), prepend=np.zeros((1, n)), axis=0) / gaps[:, None]
    k[1:, 1:] += alpha * diff.T @ diff
    # Hold the last load fixed during correction. Eliminate the earlier
    # free loads by minimizing the relative changes of strain and load.
    delta = target - q[-1]
    middle = k[1:-1, 1:-1]
    b = -k[1:-1, 0] - delta * k[1:-1, -1]
    if hold:
        p = trial[SITE]
        e = 1.0e-6 * np.eye(4)
        grad = (yield_margin(p + e) - yield_margin(p - e)) / (2.0e-6)
        g = grad @ dt[SITE]
        rhs = 1.0e-7 - yield_margin(p[None])[0] - g[0] - delta * g[-1]
        x, y = np.linalg.solve(middle, np.column_stack([b, g[1:-1]])).T
        if abs(g[1:-1] @ y) < 1.0e-14:
            raise plane.NoReturn("inactive constraint")
        x = x + y * ((rhs - g[1:-1] @ x) / (g[1:-1] @ y))
    else:
        x = np.linalg.solve(middle, b)
    w = np.r_[1.0, x, delta]
    return np.stack([a @ w for a in derivatives]), w[1:]


def evaluate(m, prior, dv, q, hold):
    s = prior
    residual = []
    for i in range(len(q)):
        if i == len(q) - 1 and hold:
            trial = s[SITE] + plane.CE @ (m.B[3 * SITE : 3 * SITE + 3] @ dv[i])
            residual.append(abs(yield_margin(trial[None])[0] - 1.0e-7) / 500)
        error, _, s, *_ = m.evaluate(dv[i], s, q[i], F, False)
        residual.append(error)
    return max(residual)


def commit(m, base, dv, q, its):
    state = base
    for v, p in zip(dv, q, strict=True):
        require(0 < p - state.load <= 1 / 16 and p <= 1, "invalid step")
        u = state.hist[-1] + v
        error, _, s, _, plast, strain = m.evaluate(
            u - state.hist[-1], state.stress, p, F, False
        )
        require(error < 1e-9, "unbalanced state")
        state = State(
            state.rows + [[p, error, plast, strain, its]], state.hist + [u], s
        )
    return state


def solve(m, base, q, u, target, alpha=0.1, hold=True, limit=16):
    require(len(q) >= 3 and q[-1] < target <= 1 and alpha > 0, "invalid target")
    dv = np.diff(u, axis=0, prepend=base.hist[-1][None])
    start = base.load
    norm = evaluate(m, base.stress, dv, q, hold)
    for it in range(limit):
        step, change = correction(m, base.stress, dv, q, start, target, alpha, hold)
        for k in range(8):
            w = 2.0 ** (-k)
            y = dv + w * step
            levels = q + w * change
            if k == 0:
                levels[-1] = target
            gaps = np.diff(levels, prepend=start)
            if np.min(gaps) <= 0 or np.max(gaps) > 1 / 16:
                continue
            try:
                new = evaluate(m, base.stress, y, levels, hold)
            except plane.NoReturn:
                continue
            if new < 3e-10 and levels[-1] == target:
                return commit(m, base, y, levels, it + 1)
            if new < max(norm, abs(target - q[-1])) * (6 if it < 4 and k == 0 else 1):
                q, dv, norm = levels, y, new
                print(
                    it,
                    round(q[-1], 10),
                    k,
                    f"{norm:.3g}",
                    round(np.min(gaps) * 1e6, 1),
                    flush=True,
                )
                break
        else:
            return None
    return None


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("src", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("keep", type=int)
    p.add_argument("steps", type=float, nargs="+")
    p.add_argument("--alpha", type=float, default=0.1)
    p.add_argument("--free", action="store_true")
    p.add_argument("--limit", type=int, default=16)
    opt = p.parse_args()
    m = Probe()
    base, q, u = load(m, opt.src, opt.keep)
    opt.out.mkdir()
    for i, h in enumerate(opt.steps):
        p = min(1.0, q[-1] + h)
        try:
            state = solve(m, base, q, u, p, opt.alpha, not opt.free, opt.limit)
        except plane.NoReturn:
            state = None
        print("trial", i, h, state.load if state else None, flush=True)
        if state:
            write(m, state, opt.out / f"trial-{i}.npz")
            if p == 1.0:
                break
