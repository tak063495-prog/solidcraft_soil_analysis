"""Closed-face displacement bounds on the retained 834th contact increment."""

import json
import math
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
P23 = HERE.with_name("2026-11-29-remaining-p23")
sys.path.insert(0, str(P23))
from face_data import P21, chain, loc, proof

R = 1e-8


def load(sign, stop=835):
    if sign == "minus":
        folder = P23 / "c02"
        record = folder / "minus-recertification.json"
        stem = "recert-minus-834"
    else:
        folder = P21 / "c02/834-tight"
        record = folder / "plus.json"
        stem = "plus-834"
    rows = json.loads(record.read_text(encoding="utf-8"))
    row = rows["steps"][-1]
    assert row["step"] == 834 and rows["start"] == (829 if sign == "minus" else 830)
    assert all(s["unresolved_constitutive_leaves"] == 0 for s in rows["steps"])
    assert all(s["included"] for s in rows["steps"][:-1])
    radii = [rows["start_radius_m"]] + [
        s["certified_radius_m"] for s in rows["steps"][:-1]
    ]
    assert radii[-1] == row["previous_radius_m"]
    with np.load(folder / (stem + "-history.npz")) as z:
        hist = dict(z)
    with np.load(folder / (stem + "-direct.npz")) as z:
        direct = dict(z)
    orig, _, gains, law, data = chain.face.setup(sign)
    mask = np.zeros(len(gains), bool)
    mask[hist["parent"]] = True
    mesh, parent = loc.refine(orig, mask)
    selected = mask[parent]
    np.testing.assert_array_equal(parent[selected], hist["parent"])
    os.environ["P11_TEST_WEIGHT"] = "1"
    red = chain.face.Reduction(mesh, np.concatenate([m[-2] for m in mesh]))
    kt, kn, mu = [
        law[k]
        for k in (
            "tangential_stiffness_kpa_m",
            "normal_stiffness_kpa_m",
            "friction_coefficient",
        )
    ]
    A, ix = proof.p18.p15.fixed_inverse(red, kn, kt)
    np.testing.assert_allclose(
        A @ direct["center_kn"].ravel()[red.free],
        direct["center_after_inverse_m"],
        rtol=0,
        atol=2e-22,
    )
    start = rows["start"]
    p13 = json.loads((chain.P13 / "c02" / (sign + ".json")).read_text(encoding="utf-8"))
    assert p13["step"] == start and p13["certified_radius_m"] == radii[0]
    assert p13["radius_m"] == R and 834 <= stop <= len(data["u"])
    return SimpleNamespace(
        rows=rows,
        clock=data["clock"][start - 1 : stop],
        mesh=mesh,
        red=red,
        A=A,
        ix=ix,
        kt=kt,
        kn=kn,
        mu=mu,
        start=start,
        u=data["u"][start - 1 : stop],
        p13=p13,
        prev=data["u"][start - 2],
        radii=radii,
        hist=hist,
        selected=selected,
        direct=direct,
        row=row,
        sign=sign,
    )


def spectral_upper(matrix):
    """Frobenius norm of repeated squares bounds the spectral radius from above."""
    norm = np.linalg.norm(matrix)
    if norm == 0:
        return 0.0
    power = matrix / norm
    for _ in range(5):
        power = power @ power
    return norm * (np.linalg.norm(power) ** (1 / 32) + 1e-9)


def grams(ctx, active):
    # Jensen on each degree-four Bernstein patch. The integral of each
    # Bernstein basis function is area / 15. Scatter both jump signs before
    # taking norms, so shared DOFs cannot be independently maximized.
    left = np.zeros_like(ctx.A)
    right = np.zeros_like(ctx.A)
    trace = 0.0
    for (sl, _, ids, *_), block in zip(ctx.red.blocks, ctx.mesh, strict=True):
        take = active[sl]
        if not take.any():
            continue
        W = block[1].reshape(-1, 15, 15)[take]
        weights = block[-2][take] / 15
        m = W.reshape(-1, 15).T @ (W * weights[:, None, None]).reshape(-1, 15)
        trace += 2 * np.trace(m)
        for axis in range(3):
            ia, ib = [ctx.ix[3 * nodes + axis] for nodes in ids]
            assert min(ia.min(), ib.min()) >= 0
            if axis < 2:
                col = ctx.A[:, ib] - ctx.A[:, ia]
                left += col @ m @ col.T
            for a, b, s in [(ia, ia, 1), (ib, ib, 1), (ia, ib, -1), (ib, ia, -1)]:
                right[np.ix_(a, b)] += s * m
    # Pad even when signed columns nearly cancel.
    l2 = spectral_upper(left) + 1e-9 * trace * np.linalg.norm(ctx.A) ** 2
    r2 = spectral_upper(right) + 1e-9 * trace
    return math.sqrt(l2), math.sqrt(r2)
