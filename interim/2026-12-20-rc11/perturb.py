"""Trace local roots at fixed history and compare tangent and secant responses."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / "2026-12-20-rc10"
sys.path.insert(0, str(PREV))
from arc import F, Solver, plane, require, start


def trial(m, base, p, v):
    for _ in range(12):
        try:
            gap, res, _, D, _, _ = m.evaluate(v, base.stress, p, F, True)
            if gap < 2e-12:
                return (base.hist[-1] + v) - base.hist[-1]
            correction = m.stiffness(D).solve(-res)
        except (plane.NoReturn, RuntimeError):
            return
        v = v + correction
    return None


def source(work):
    doc = json.loads((PREV / "roots.json").read_bytes())
    record = json.loads((PREV / "turning.json").read_bytes())
    for name, key in (("roots", doc["sha256"]), ("deep", record["sha256"]["deep"])):
        require(
            hashlib.sha256((work / (name + ".npz")).read_bytes()).hexdigest() == key,
            "changed input",
        )
    m = Solver()
    base = start(m, work / "deep.npz", 122)
    with np.load(work / "roots.npz") as z:
        require(float(z["p"]) == doc["load"] and len(z["du"]) == 5, "wrong roots")
        return m, base, doc["load"], z["du"]


def tangent(m, base, p, v):
    gap, _res, _, D, _, _ = m.evaluate(v, base.stress, p, F, True)
    require(gap < 1e-9, "invalid center")
    K = m.stiffness(D)
    dv = K.solve(m.load)
    eps = (m.B @ dv).reshape(-1, 3)
    check = m.BT @ (m.w * np.einsum("ijk,ik->ij", D, eps)).ravel() - m.load
    require(np.linalg.norm(check) / m.norm < 1e-7, "linear solve")
    return dv


def run(work):
    m, base, p, seeds = source(work)
    roots = []
    for i, initial in enumerate(seeds):
        v = trial(m, base, p, initial)
        require(v is not None and np.linalg.norm(v - initial) < 1e-6, "changed root")
        dv = tangent(m, base, p, v)
        print("root", i + 1, m.load @ dv, np.linalg.norm(dv), flush=True)
        roots.append((i, 0, p, v))
        for k in (9, 8, 7, 6, 5):
            h = 10.0 ** (-k)
            for sign in (-1, 1):
                value = p + sign * h
                u = trial(m, base, value, v + sign * h * dv)
                if u is None:
                    continue
                error = np.linalg.norm((u - v) / (value - p) - dv) / np.linalg.norm(dv)
                print(i + 1, k, sign, round(error, 6), m.load @ u, flush=True)
                roots.append((i, k * sign, value, u))
    with (work / "perturbed.npz").open("xb") as fp:
        np.savez_compressed(
            fp,
            keys=[a[:2] for a in roots],
            loads=[a[2] for a in roots],
            du=[a[3] for a in roots],
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
