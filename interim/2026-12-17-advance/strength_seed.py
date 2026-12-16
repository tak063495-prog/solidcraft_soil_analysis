"""Full gravity trials with a fixed incoming stress and a temporary strength predictor."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from sensitivity import F, Probe, load, plane, probe, require, write


def advance(m, base, fields, guess, trace, budget):
    start = m.iterations
    goal = 1.0
    stress = base.stress.copy()
    v = fields[-1] - base.hist[-1]
    full = probe(m, base, goal, v, 25)
    trace.append([len(base.hist), F, full is not None])
    if full is not None:
        return full
    # The auxiliary solves only generate displacement seeds.
    for f in guess:
        start_v = v * max(0.0, (f - 1.0) / (F - 1.0))
        new = m.newton(start_v, stress, goal, f, [0.0], 25)
        trace.append([len(base.hist), f, bool(new)])
        if new is not None:
            break
    if new is None:
        return
    v = new[0]
    h = 0.025
    best = f
    while h > 1.0e-6 and m.iterations - start < budget:
        t = min(F, f + h)
        _, _, _, D, _, _ = m.evaluate(v, stress, goal, f, True)
        plus = m.stage(v, stress, goal, f + 1.0e-6, 0.0, False)[1]
        minus = m.stage(v, stress, goal, f - 1.0e-6, 0.0, False)[1]
        try:
            seed = v + (t - f) * m.direction(D, (plus - minus) / 2.0e-6)
        except plane.NoReturn:
            break
        if t == F:
            node = probe(m, base, goal, seed, 32)
            trace.append([len(base.hist), t, node is not None])
            if node is not None:
                return node
            new = None
        else:
            new = m.newton(seed, stress, goal, t, [0.0], 22)
            trace.append([len(base.hist), t, new is not None])
        if new is None:
            h = (t - f) * 0.5
        else:
            v = new[0]
            f = t
            best = t
            h *= 1.5
    print("aux", len(base.hist), best, m.iterations, flush=True)


def run(opt):
    m = Probe()
    m.iterations = 0
    trace = []
    require(not opt.out.exists(), "existing output")
    for k in opt.keep:
        base, _, u = load(m, opt.src, k)
        require(0 < 1 - base.load <= 1 / 16, "invalid load step")
        initial = base.stress.copy()
        out = advance(m, base, u, [1.345, 1.33, 1.30, 1.25, 1.18], trace, opt.budget)
        require(np.array_equal(initial, base.stress), "changed prior")
        print("trial", k, out is not None, m.iterations, flush=True)
        if out:
            write(m, out, opt.out)
            break
    with opt.out.with_suffix(".json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(
            {
                "sha256": hashlib.sha256(opt.src.read_bytes()).hexdigest(),
                "target": 1.0,
                "factor": F,
                "full_candidate": opt.out.exists(),
                "trials": trace,
            },
            f,
            indent=2,
            allow_nan=False,
        )
        f.write("\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("src", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("keep", nargs="+", type=int)
    cli.add_argument("--budget", default=240, type=int)
    run(cli.parse_args())
