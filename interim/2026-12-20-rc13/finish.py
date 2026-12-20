"""Search the final target without changing the strength, supports or earlier loads."""

import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from transfer import F, Solver, read, require, start, trial, write


def run(work, mode):
    m = Solver()
    q, h, f = read(m, work / "past-mid.npz")
    extra = work / "extra-68.npz"
    doc = json.loads(Path(__file__).with_name("later.json").read_bytes())["68"]
    require(
        hashlib.sha256(extra.read_bytes()).hexdigest() == doc["sha256"],
        "wrong final midpoint",
    )
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "tail.npz"
        with np.load(work / "past-mid.npz") as orig, np.load(extra) as end:
            data = {k: orig[k] for k in orig.files}
            for k in ("progress", "u"):
                data[k] = np.concatenate((data[k][:68], end[k]))
            data["stress"] = end["stress"]
        np.savez_compressed(path, **data)
        base = start(m, path, 69)
        np.testing.assert_allclose(base.stress, data["stress"], atol=1.0e-8, rtol=0)
    require(
        q[-1] == 1 and base.load == (q[-1] + q[-2]) / 2 and f == F, "unknown restart"
    )
    origin = start(m, work / "past-mid.npz", 68)
    raw = h[-1] - h[-2]
    if mode == 0:
        # Vary the initial stress only while building the predictor.
        # Only the unmodified base state is ever passed to trial().
        v = raw
        t = 0.0
        dt = 0.05
        last = None
        while m.iterations < 450 and t < 1.0 and dt >= 1.0e-5:
            x = min(1.0, t + dt)
            stress = origin.stress + x * (base.stress - origin.stress)
            seed = v if last is None else v + (v - last[1]) * ((x - t) / (t - last[0]))
            answer = m.newton(seed, stress, 1.0, F, [0.0], 23)
            if answer is None:
                dt *= 0.5
                continue
            last = t, v
            t, v = x, answer[0]
            dt = min(0.12, dt * 1.5)
            print("predictor", t, m.iterations, flush=True)
        seeds = (v, v * 0.5, v * 1.5, v * 2, v - raw * 0.5)
    else:
        # Vary the load factor, using the same actual stress at each trial.
        seeds = []
        for scale in (0.01, 0.1, 0.25, 0.5, 0.75, 1.25, 1.5, 2.0, 0.9):
            p = base.load + (1 - base.load) * scale
            response = m.newton(scale * 0.5 * raw, base.stress, p, F, [0.0], 22)
            if response is None:
                continue
            print("load predictor", scale, m.iterations, flush=True)
            seeds.extend([response[0], response[0] / scale])
        seeds.extend([a * raw for a in (-0.1, -1, 1, 1.5, 3.0)])
    for seed in seeds:
        next_state = trial(m, base, 1.0, seed, 38)
        if next_state is not None:
            write(m, next_state, work / f"finish-{mode}.npz")
            print("reached", mode, next_state.rows[-1], m.iterations, flush=True)
            return
    print("stalled", mode, m.iterations, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]), int(sys.argv[2]))
