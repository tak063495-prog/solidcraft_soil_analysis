"""Replace only the normal quadrature during the second opening transition.

Both solves start from the same d4 history. The previous fully open
configuration lets us initialize tangential traction exactly to zero.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from cycle import HERE, KN, KT, D, external, linearize, normal, problem, replay, require

# isort: split
from active_contact import sp

START, FIRST, LAST = 2003, 3544, 3613
DEPTH = 7


def solve(work, side, weekly):
    state = problem(side, 4)
    g, clock, E, free, h, w, _, M, boundary, _ = state
    _, _, values, _, _, ix, *_ = sp.chain.sources(g, side)
    ix = np.asarray(ix)
    path = work / ("cycle" + side + ".npz")
    record = json.loads((HERE / "cycles.json").read_bytes())["4" + side]
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"],
        "changed restart",
    )
    with np.load(path, allow_pickle=False) as data:
        u0 = data["u"]
    prev = h @ (E @ u0[START - 1]).reshape(25, 3)
    require(prev[:, 2].min() >= 0, "restart must be fully open")
    tau = np.zeros((len(w), 2))
    for j in range(START + 1, FIRST):
        gap, prev, tau, *_ = replay(state, u0[j - 1], prev, tau, clock[j - 1])
        require(gap < 1e-10, "d4 prefix")
    K = g.k + E.T @ np.kron(M, np.diag(D)) @ E
    inv = np.linalg.solve(K[np.ix_(free, free)], np.eye(free.sum()))
    B = E[:, free]
    transfer = inv @ B.T * np.tile(D, 25)
    H = B @ transfer
    results = []
    for j in range(FIRST, LAST + 1):
        row = clock[j - 1]
        u = boundary[j - 1].copy()
        load = external(g, row)
        u[free] = inv @ (load - g.initial - K @ u)[free]
        initial = E @ u
        y = E @ u0[j - 1]
        for it in range(20):
            f, tangent = linearize(h, w, y, prev, tau / KT, row[2])
            # Use the d4 derivative as a quasi-Newton predictor only.
            f[2::3] = M @ y[2::3] - normal(y[2::3], ix)
            residual = y - initial - H @ f
            if max(abs(residual)) < 1.5e-17:
                break
            y -= np.linalg.solve(np.eye(75) - H @ tangent, residual)
        else:
            raise ValueError(("failed", side, j))
        u[free] += transfer @ f
        # Reassemble at the recovered full displacement, without using the condensed residual.
        _, prev, tau, counts, *_ = replay(state, u, prev, tau, row)
        contact = np.empty((25, 3))
        contact[:, :2] = h.T @ (w[:, None] * tau)
        contact[:, 2] = KN * normal((E @ u)[2::3], ix)
        gap = np.linalg.norm(
            (g.k @ u + g.initial - load + E.T @ contact.ravel())[free]
        ) / max(1, np.linalg.norm(load))
        require(gap < 1e-10, "reassembled force")
        results.append((u, gap, it + 1))
        print(side, j, it + 1, gap, counts, flush=True)
    key, ref = sp.saved(weekly, side, 4, ix, values, free)
    require(key == record["reference"], "unknown comparison")
    rows = []
    for j, (u, gap, count) in enumerate(results, FIRST):
        delta = max(abs(u - ref[j - 1]))
        rows.append(
            [j, count, float(gap), float(delta), float(max(abs(u - u0[j - 1])))]
        )
    print("peak before and after", side, rows[3604 - FIRST], max(r[3] for r in rows))
    return {"depth": DEPTH, "restart": record["sha256"], "side": side, "rows": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("weekly", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = solve(opt.work, opt.side, opt.weekly)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, allow_nan=False, indent=2)
            fp.write("\n")
    else:
        require(
            data == json.loads((HERE / ("normal-" + opt.side + ".json")).read_bytes()),
            "different result",
        )
