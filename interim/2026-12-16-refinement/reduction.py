"""Separate fixed-strength loading from strength reduction at constant self weight."""

import argparse
import time
from pathlib import Path

import numpy as np
from advance import Continuation, require


def run(m, steps, out, increment, maximum, lower, limit, mode):
    s = np.zeros((len(m.w), 4))
    u = np.zeros(len(m.load))
    history = []
    progress = []
    m.iterations = 0
    start = time.monotonic()

    def save():
        np.savez_compressed(
            out,
            coords=m.coords,
            cells=m.cells,
            free=m.free,
            load=m.load,
            u=np.array(history).reshape(-1, len(u)),
            progress=np.array(progress).reshape(-1, 6),
            stress=s,
            ids=m.ids,
        )

    for phase, end, nominal in [(0, 1.0, 1 / steps), (1, maximum, increment)]:
        p = float(phase)
        pred = np.zeros_like(u)
        h = nominal
        while p < end - 1e-12:
            target = min(round(p + h, 12), end)
            if phase and p < 1.35 < target:
                target = 1.35
            load, F = (1.0, target) if phase else (target, 1.0)
            guess = (target - p) * pred
            trial = m.newton(guess, s, load, F, [0.0], limit)
            if trial is None and mode == "both" and h >= nominal / 8:
                trial = m.newton(guess, s, load, F, [0.025, 0.002, 0.0], limit)
            if trial is None:
                print("cut", load, F, m.iterations, flush=True)
                h = (target - p) / 2
                if h < lower or m.iterations >= 2500:
                    save()
                    print("stopped", p, "next", target, flush=True)
                    return False
                continue
            dv, _, it = trial
            nxt = u + dv
            gap, _, s, _, count, dep = m.evaluate(nxt - u, s, load, F, False)
            require(gap < 1.0e-9, "roundoff in committed state")
            pred = dv / (target - p)
            p = target
            u = nxt
            history.append(u)
            progress.append([load, gap, count, dep, it, F])
            print(
                len(history),
                load,
                F,
                gap,
                m.iterations,
                dep,
                round(time.monotonic() - start, 2),
                flush=True,
            )
            if len(history) % 10 == 0 or F == 1.35:
                save()
            h = min(h * 2, nominal)
    save()
    return True


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--increment", type=float, default=0.025)
    p.add_argument("--maximum", type=float, default=1.45)
    p.add_argument("--minimum", type=float, default=0.000025)
    p.add_argument("--limit", type=int, default=32)
    p.add_argument("--mode", choices=("direct", "both"), default="direct")
    opt = p.parse_args()
    if (
        opt.out.exists()
        or not 0 < opt.minimum < opt.increment
        or opt.maximum <= 1
        or opt.steps <= 0
    ):
        p.error("invalid settings")
    if not run(
        Continuation(opt.n, opt.order),
        opt.steps,
        opt.out,
        opt.increment,
        opt.maximum,
        opt.minimum,
        opt.limit,
        opt.mode,
    ):
        raise SystemExit("incomplete reduction")
