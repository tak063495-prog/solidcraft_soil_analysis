"""Analyze the last increment using the same incoming stress for each correction."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-continued"))
from frozen import predict
from original_tri6 import plane, require
from probe import Probe, determinant_sign
from search import F, initial, probe


def inspect(src, out, *, fixed=False):
    m = Probe()
    with np.load(src) as f:
        k = len(f["u"]) - 1
        v = f["u"][-1] - f["u"][-2]
        p = f["progress"][-1, 0]
    base = initial(m, src, [k])[k]
    stress = base.stress.copy()
    h = 0.0 if fixed else 0.00002
    while h > 1e-10:
        d = predict(m, base, v, p)
        t = min(1.0, p + h)
        m.trace = []
        trial = probe(m, base, t, v + (t - p) * d)
        print("trial", p, h, bool(trial), m.iterations, flush=True)
        if trial is not None:
            v = trial.hist[-1] - base.hist[-1]
            p = t
            if p == 1.0:
                break
            h *= 1.5
            continue
        h *= 0.5
    require(np.array_equal(stress, base.stress), "mutated")
    root = m.stage(v, stress, p, F, 0.0, True)
    D = root[2]
    lu = m.stiffness(D)
    tangent = lu.solve(m.load)
    print(
        "root",
        p,
        determinant_sign(lu),
        np.linalg.norm(tangent),
        tangent @ m.load,
        flush=True,
    )
    findings = []
    for delta in (1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 1.0 - p):
        m.trace = []
        t = p + delta
        g, _, A, bad = m.stage(v + delta * tangent, stress, t, F, 0.0, True)
        diff = np.linalg.norm(A - D, axis=(1, 2))
        order = np.argsort(-diff)
        lu1 = m.stiffness(A)
        item = {
            "delta": float(delta),
            "bad": int(bad),
            "gap": g,
            "sign": determinant_sign(lu1),
            "count": int((diff > 1000).sum()),
            "changes": [],
        }
        for j in order[:8]:
            if diff[j] < 10:
                break
            B = m.B[3 * j : 3 * j + 3]
            factor = m.w[j, 0] * (A[j] - D[j])
            S = np.eye(3) + factor @ (B @ lu.solve(B.T.toarray()))
            e, i = divmod(int(j), 3)
            loc = plane.quadrature(2)[0][i] @ m.coords[m.cells[e, :3]]
            item["changes"].append(
                [int(j), float(diff[j]), float(np.linalg.det(S)), loc.tolist()]
            )
        print(
            item["delta"], item["sign"], item["count"], item["changes"][:2], flush=True
        )
        findings.append(item)
    np.savez_compressed(out.with_suffix(".npz"), v=v, q=p)
    out.with_suffix(".json").write_text(
        json.dumps(
            {
                "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
                "load": float(p),
                "sign": determinant_sign(lu),
                "trials": findings,
            },
            indent=2,
            allow_nan=False,
        )
        + "\n",
        encoding="utf8",
    )


if __name__ == "__main__":
    inspect(*map(Path, sys.argv[1:3]), fixed="--fixed" in sys.argv[3:])
