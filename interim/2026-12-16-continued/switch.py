"""Identify changes of tangent between consecutive trials, preserving the incoming stress."""

import json
import sys
from pathlib import Path

import numpy as np
from original_tri6 import plane
from probe import Probe, determinant_sign
from slope_audit import sha


def investigate(path, out):
    with np.load(path, allow_pickle=False) as s:
        u = s["u"][-2:]
        p = s["progress"][-2:, 0]
        old = s["stress"]
    before = old.copy()
    result = {"sha256": sha(path), "start": float(p[1]), "trials": []}
    for step in [1.0 - p[1], 1.0 / 65536, 1.0 / (1 << 24)]:
        if step > 1.0 - p[1]:
            continue
        m = Probe()
        target = p[1] + step
        v = (u[-1] - u[-2]) * (step / (p[1] - p[0]))
        trial = m.newton(v, old, target, 1.35, [0.0], 40)
        np.testing.assert_array_equal(old, before)
        item = {"target": float(target), "solved": trial is not None, "trace": m.trace}
        end = m.trace[-1]
        if trial is None and len(end["trials"]) == 12 and end["trials"][-1] is not None:
            _, _, A, _ = m.stage(m.last_base, old, target, 1.35, 0.0, True)
            m.trace.pop()
            _, _, B, _ = m.stage(m.last_trial, old, target, 1.35, 0.0, True)
            m.trace.pop()
            changes = np.linalg.norm(B - A, axis=(1, 2))
            k = int(changes.argmax())
            e, q = divmod(k, 3)
            point = plane.quadrature(2)[0][q] @ m.coords[m.cells[e, :3]]
            item.update(
                element=e,
                point=q,
                xz_m=point.tolist(),
                tangent_jump_kpa=float(changes[k]),
                next_kpa=float(np.partition(changes, -2)[-2]),
                elastic=[np.array_equal(v[k], plane.CE[:3]) for v in (A, B)],
            )
            if changes[k] > 1.0:
                try:
                    lu = m.stiffness(A)
                    G = m.B[3 * k : 3 * k + 3]
                    small = np.eye(3) + m.w[k, 0] * (B[k] - A[k]) @ (
                        G @ lu.solve(G.T.toarray())
                    )
                    item.update(
                        determinant_ratio=float(np.linalg.det(small)),
                        det_sign=[
                            int(determinant_sign(lu)),
                            int(determinant_sign(m.stiffness(B))),
                        ],
                    )
                except RuntimeError:
                    item.update(singular=True)
        print(
            float(target),
            item.get("element"),
            item.get("xz_m"),
            item.get("elastic"),
            item.get("determinant_ratio"),
            end["residual"],
            len(end["trials"]),
            flush=True,
        )
        result["trials"].append(item)
    with out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    investigate(*map(Path, sys.argv[1:3]))
