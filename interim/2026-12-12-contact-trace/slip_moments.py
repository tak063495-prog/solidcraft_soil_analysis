"""Integrate slip histories on a closed face, including interpolation remainders."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from nominal import mass, project_coeff
from trace_bound import chain, loc

DEPTH = 4


def case(label):
    path = HERE / f"{label}-local.json"
    data = json.loads(path.read_bytes())
    assert data["case"] == label
    rows = verify(data)
    with np.load(HERE / f"{label}-hinge.npz", allow_pickle=False) as cache:
        u = cache["u"]
    targets = [i for i, r in enumerate(rows) if r["step"] % 8 == 0]
    assert [rows[i]["step"] for i in targets] == (
        [832, 840, 848] if label == "minus" else [832, 840, 848, 856]
    )
    assert len(rows) == len(u)
    return (
        rows,
        u[: targets[-1] + 1],
        targets,
        hashlib.sha256(path.read_bytes()).hexdigest(),
    )


def moments(h, weight, gram):
    # h has two components and fifteen quartic Bernstein coefficients per patch.
    integrated = weight @ h.mean(axis=1)
    squared = weight @ ((gram @ h) * h).sum(axis=(1, 2))
    assert squared >= 0 and np.isfinite(integrated).all() and math.isfinite(squared)
    return integrated, squared


def integrate(label, stop=None):
    if not __debug__:
        raise ValueError("assertions required")
    rows, u, targets, digest = case(label)
    mesh, _, _, law, _ = chain.face.setup(label.split("-")[0])
    kt = law["tangential_stiffness_kpa_m"]
    km = law["normal_stiffness_kpa_m"] * law["friction_coefficient"]
    assert kt == 200000 and km == 300000
    split = loc.subdivision()
    gram = mass()
    counts = [0] * (DEPTH + 1)
    # Vector integral, squared L2 norm, L1 and squared L2 interpolation bounds.
    totals = np.zeros((len(targets), 5))
    area = 0.0

    def batch(cells, weights, jumps, level):
        nonlocal area
        if stop and stop.exists():
            raise RuntimeError("stop requested")
        h = np.zeros((len(cells), 15, 2))
        bound = np.zeros(len(cells))
        subdivide = np.zeros(len(cells), dtype=bool)
        estimates = []
        for i, jump in enumerate(jumps):
            coeff = cells @ jump
            assert np.max(coeff[:, :, 2]) < -1e-11 * np.max(np.abs(u[i]))
            values, err, mixed = project_coeff(
                kt * coeff[:, :, :2] + h, -km * coeff[:, :, 2], hinge=True
            )
            h = h + values
            bound = bound + err
            subdivide |= mixed
            if i in targets:
                estimates.append((-h / kt, (bound * (1 + 1e-9) + (i + 1) * 1e-10) / kt))
        subdivide |= bound > 1e-4
        if level == DEPTH:
            subdivide[:] = False
        keep = ~subdivide
        if keep.any():
            counts[level] += int(keep.sum())
            w = weights[keep]
            area += float(w.sum())
            for row, (values, err) in zip(totals, estimates, strict=True):
                integral, squared = moments(values[keep], w, gram)
                row[:2] += integral
                row[2] += squared
                row[3] += w @ err[keep]
                row[4] += w @ (err[keep] ** 2)
        indices = np.flatnonzero(subdivide)
        for first in range(0, len(indices), 128):
            k = indices[first : first + 128]
            children = (split[None] @ cells[k, None]).reshape(-1, 15, 15)
            batch(children, np.repeat(weights[k] / 4, 4), jumps, level + 1)

    for ids, raw, _, sign, areas, _ in mesh:
        nodal = u.reshape(len(u), -1, 3)
        jumps = (nodal[:, ids[1]] - nodal[:, ids[0]]) * [1, 1, sign]
        cells = raw.reshape(-1, 15, 15)
        assert len(cells) == len(areas) and np.all(areas > 0)
        for j in range(0, len(cells), 512):
            batch(cells[j : j + 512], areas[j : j + 512], jumps, 0)
            print(label, len(cells), j, counts, flush=True)
    assert (
        abs(area - 1) < 1e-11
        and sum(v * 4 ** (DEPTH - i) for i, v in enumerate(counts)) == 6080 * 4**DEPTH
    )
    records = []
    for i, row in zip(targets, totals, strict=True):
        history = rows[i]["history"] / kt
        # Total area is 1 m², so Cauchy-Schwarz gives the same numerical
        # history contribution to the vector integral as to the L2 norm.
        pad = 1e-15
        records.append(
            {
                "step": rows[i]["step"],
                "integral_m3": row[:2].tolist(),
                "l2_m2": math.sqrt(row[2]),
                "history_l2_m2": history,
                "integral_interpolation_m3": row[3],
                "l2_interpolation_m2": math.sqrt(row[4]),
                "integral_radius_m3": (history + row[3]) * (1 + 1e-9) + pad,
                "l2_radius_m2": (history + math.sqrt(row[4])) * (1 + 1e-9) + pad,
            }
        )
    return {
        "case": label,
        "local_sha256": digest,
        "depth": DEPTH,
        "counts": counts,
        "area_m2": area,
        "records": records,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("output", type=Path)
    p.add_argument("--stop", type=Path)
    args = p.parse_args()
    if args.output.exists():
        p.error("output already exists")
    result = integrate(args.case, args.stop)
    with args.output.open("x", encoding="utf8", newline="\n") as out:
        print(json.dumps(result, indent=2, allow_nan=False), file=out)
