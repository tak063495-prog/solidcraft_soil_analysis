"""Attribute C-02 displacement errors to the P8 load defect of each increment.

This calculation uses floating point. The independent interval certificates
for slip and force are not affected. No displacement history is replaced.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from secant import KN, KT, advance, secant

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc6"))
from trace_slip import area, sp

# isort: split
from local_slip import triangles
from traction_replay import P8, active_rule
from traction_rule import quadrature, shape_at

FIRST, LAST = 830, 868


def gram(indices):
    """Degree-eight products of tangential displacement interpolation functions."""
    chosen = area()
    cells = triangles()
    w, points, _ = quadrature(6)
    weights = np.tile(w, len(cells))
    xy = (points @ cells).reshape(-1, 2)
    lam = np.column_stack(
        (1 - xy.max(axis=1), abs(xy[:, 0] - xy[:, 1]), xy.min(axis=1))
    )
    shape = np.zeros((len(xy), 25))
    for f, part in enumerate(np.array_split(np.arange(len(xy)), 2)):
        shape[np.ix_(part, indices[f])] = shape_at(lam[part])
    weights = weights * chosen.repeat(len(w)) / len(cells)
    g = shape.T @ (weights[:, None] * shape)
    np.testing.assert_allclose(g.sum(), 251 / 2048, rtol=0, atol=1e-13)
    return g


def project(jump, parts, g):
    """Signed inner products with the observed two-component jump mismatch."""
    y = jump.reshape(25, 3)[:, :2]
    v = parts.reshape(25, 3, -1)[:, :2]
    gy = g @ y
    sq = float(np.sum(gy * y))
    if sq <= 0:
        raise ValueError("zero jump error")
    return sq, np.einsum("ij,ijk->k", gy, v) / sq


def assemble(shape, weight, jac):
    """Sum per-point secants in the interface coordinates."""
    law = np.broadcast_to(np.diag([KT, KT, KN]), (len(shape), 3, 3)).copy()
    law[:, :2] -= KT * jac
    return np.einsum(
        "na,nij,nb->aibj", shape, weight[:, None, None] * law, shape, optimize=True
    ).reshape(75, 75)


def compute(base):
    c = sp.chain
    g = c.geometry()
    side = "minus"
    history, head = sp.chain_to(LAST)
    clock, _, all_u, ids, other, ix, xy, _hashes = c.sources(g, side)
    free = np.isnan(g.constraint)
    rec, reference = sp.saved(base, side, 6, ix, all_u, free)
    src, actual = sp.saved(base, side, "p8", ix, all_u, free)
    with np.load(P8 / side / "slip.npz") as data:
        h, _ = active_rule(data["position"][:, :2], data["parent"], data["weight"], ix)
        w = data["weight"]
        np.testing.assert_allclose(h @ xy, data["position"][:, :2], rtol=0, atol=2e-14)
    G = gram(ix)
    E = np.kron(np.eye(250)[ids] - np.eye(250)[other], np.eye(3))
    B = E[:, free]
    k = g.k[np.ix_(free, free)]
    inv = np.linalg.solve(k, np.eye(len(k)))
    H = B @ inv
    compliance = H @ B.T
    ua = ub = np.zeros((len(h), 2))
    width = LAST - FIRST + 1
    memory = np.zeros((len(h), 2, width + 1))
    weights = h.T * w
    old_a = old_b = None
    rows = []
    for step in range(FIRST - 1, LAST + 1):
        a, b = actual[step - 1], reference[step - 1]
        if step >= FIRST:
            item = history[step]["sides"][side]
            if step > FIRST and item["record"] != rec:
                raise ValueError("different reference")
            b, _ = c.move(b, free, item["correction"])
        np.testing.assert_array_equal(a[~free], b[~free])

        def point(x):
            return h @ (E @ x).reshape(25, 3)

        pa, pb = point(a), point(b)
        if step > FIRST - 1 and (
            max(
                np.linalg.norm(pa - old_a, axis=1).max(),
                np.linalg.norm(pb - old_b, axis=1).max(),
            )
            > clock[step - 1, 2]
        ):
            raise ValueError("multiple substeps")
        old_a, old_b = pa, pb
        ua, qa, ta = advance(pa, ua)
        ub, qb, tb = advance(pb, ub)
        if step == FIRST - 1:
            if np.any(ua) or np.any(ub):
                raise ValueError("sliding before onset")
            continue
        jac = secant(ta, tb)
        L = assemble(h, w, jac)

        def residual(x, q):
            return (g.k @ x + g.initial - g.load)[free] + B.T @ (weights @ q).ravel()

        exact = residual(a, qa)
        defect = residual(b, qb)
        scale = np.linalg.norm(g.load)
        if np.linalg.norm(exact) / scale >= 1e-10:
            raise ValueError("different P8 equilibrium")
        induced = KT * (memory - jac[:, :, :2] @ memory)
        bulk = np.zeros((25, 3, width + 1))
        bulk[:, :2] = (weights @ induced.reshape(len(h), -1)).reshape(25, 2, -1)
        rhs = compliance @ bulk.reshape(75, -1)
        index = step - FIRST
        rhs[:, index] -= H @ defect
        rhs[:, -1] += H @ exact
        contributions = np.linalg.solve(np.eye(75) + compliance @ L, rhs)
        local = (h @ contributions.reshape(25, -1)).reshape(len(h), 3, -1)
        local[:, :2] -= memory
        memory += jac @ local
        jump = E @ (a - b)
        error = float(abs(contributions.sum(axis=1) - jump).max())
        slip_gap = float(abs(memory.sum(axis=2) - (ua - ub)).max())
        if max(error, slip_gap) > 1e-15:
            raise ValueError(("decomposition mismatch", step, error, slip_gap))
        sq, terms = project(jump, contributions, G)
        row = {
            "step": step,
            "jump_rms_nm": float(np.sqrt(sq * 2048 / 251) * 1e9),
            "direct": float(terms[index]),
            "history": float(terms[:index].sum()),
            "roundoff": float(terms[-1]),
            "weights": terms[: index + 1].tolist(),
            "defect": float(np.linalg.norm(defect) / scale),
            "residual": float(np.linalg.norm(exact) / scale),
            "closure_m": error,
            "closure_slip_m": slip_gap,
        }
        if step >= 852:
            print(
                step,
                row["jump_rms_nm"],
                row["direct"],
                row["history"],
                row["roundoff"],
                error,
                flush=True,
            )
        rows.append(row)
    return {"stored": src, "base": rec, "chain": head, "side": side, "rows": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = compute(args.base)
    if args.out:
        with args.out.open("x", newline="\n") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        if data != json.loads((HERE / "sources.json").read_bytes()):
            raise ValueError("different decomposition")
