"""Adjoint of a sequence of Tri6 gravity steps, at fixed material and connectivity."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / "2026-12-17-advance"
sys.path.insert(0, str(PREV))
from sensitivity import Probe, plane, require, stress_map, yield_margin


def backward(m, returns, terminal):
    # Linearized equilibrium uses the true unsymmetric material tangent.
    # Each stress maps to four components, only three enter the nodal forces.
    x = terminal
    result = []
    for j in reversed(returns):
        lu = m.stiffness((j @ plane.CE)[:, :3])
        rhs = m.BT @ (x @ plane.CE).ravel()
        v = lu.solve(rhs, trans="T")
        result.append(float(v @ m.load))
        back = m.w * (m.B @ v).reshape(-1, 3)
        x = x - np.einsum("ijk,ij->ik", j[:, :3], back)
        if len(result) < len(returns):
            x = np.einsum("ijk,ij->ik", returns[-1 - len(result)], x)
    return np.array(result[::-1])


def compute(m, u, site):
    t = np.zeros((len(m.w), 4))
    prev = np.zeros_like(m.load)
    returns = []
    for field in u:
        trial = t + (m.B @ (field - prev)).reshape(-1, 3) @ plane.CE.T
        t, j = stress_map(trial)
        returns.append(j)
        prev = field
    h = 1.0e-6
    terminal = np.zeros_like(t)
    e = h * np.eye(4)
    terminal[site] = (yield_margin(trial[site] + e) - yield_margin(trial[site] - e)) / (
        2 * h
    )
    return backward(m, returns, terminal)


def run(src, site, forward=None, out=None):
    m = Probe()
    with np.load(src) as f:
        for key in ("cells", "free", "load", "coords"):
            np.testing.assert_array_equal(f[key], getattr(m, key))
        q = f["progress"][:, 0]
        g = compute(m, f["u"], site)
    require(abs(g[-1]) > 1e-9 and np.isfinite(g).all(), "degenerate surface")
    rate = -g / g[-1]
    for i in range(len(q) - 1):
        lo = max(q[i - 1] if i else 0, q[i + 1] - 1 / 16)
        hi = min((q[i - 1] if i else 0) + 1 / 16, q[i + 1])
        print(
            i + 1,
            round(q[i], 8),
            round(rate[i], 6),
            round(1e6 * max((hi - q[i]) * rate[i], (lo - q[i]) * rate[i]), 2),
            flush=True,
        )
    if forward is not None:
        digest = hashlib.sha256(src.read_bytes()).hexdigest()
        with np.load(forward) as d:
            require(
                int(d["point"]) == site and str(d["sha256"]) == digest,
                "different forward history",
            )
            k = int(d["keep"])
            require(0 < k <= len(q) - 10, "not enough forward columns")
            np.testing.assert_array_equal(d["levels"], q[k:])
            reference = d["grad"][-1]
            relative = -reference / reference[-1]
            difference = float(np.max(np.abs(relative[:-1] - rate[k:-1])))
        require(difference < 1.0e-5, "transposed gradient mismatch")
        if out is not None:
            with out.open("x", encoding="utf8", newline="\n") as f:
                json.dump(
                    {
                        "sha256": digest,
                        "site": site,
                        "keep": k,
                        "difference": difference,
                        "rate": rate[:-1].tolist(),
                        "forward": relative[:-1].tolist(),
                    },
                    f,
                    indent=2,
                    allow_nan=False,
                )
                f.write("\n")
        print("difference", difference)
    elif out is not None:
        raise ValueError("forward sensitivities required for comparison")
    return rate


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("src", type=Path)
    p.add_argument("--site", type=int, default=18716)
    p.add_argument("--forward", type=Path)
    p.add_argument("--out", type=Path)
    run(**vars(p.parse_args()))
