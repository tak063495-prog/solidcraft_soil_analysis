"""Measure the effect of closure refinement on the shared N1024 solution."""

import argparse
from pathlib import Path
import numpy as np
from uniform import ROUTES, read, require, sha, save, binary
from assess import audit, GRID, STAGES
from closure import trace

N = 1024


def peak(diff):
    require(
        diff.ndim >= 2 and len(diff) == GRID * len(STAGES) and np.isfinite(diff).all(),
        "invalid history",
    )
    index = np.unravel_index(np.argmax(np.abs(diff)), diff.shape)
    i = int(index[0])
    return dict(
        signed_delta_m=float(diff[index]),
        stage=STAGES[i // GRID],
        sample=i % GRID + 1,
        indices=[int(k) for k in index[1:]],
    )


def differences(left, right):
    common = {}
    for field in (
        "u",
        "plastic_slip",
        "accumulated",
        "contact_status",
        "material_return",
    ):
        a, b = (h.grid(field, GRID) for h in (left, right))
        require(
            a.shape == b.shape and len(a) == len(STAGES) * GRID, "nonmatching grids"
        )
        if field in ("contact_status", "material_return"):
            common[field] = dict(mismatches=int(np.count_nonzero(a != b)))
            continue
        change = b - a
        common[field] = peak(change)
        if field == "plastic_slip":
            i = (STAGES.index("recontact") + 1) * GRID - 1
            common[field]["recontact_end_delta_m"] = change[i].tolist()
    return common


def inspect(base, work):
    before = read(base / "report.json")
    meta = read(work / "build.json")
    require(
        meta["baseline_sha256"] == sha(base / "report.json")
        and meta["closure_width_ratio"] == 1 / 64,
        "wrong reference",
    )
    for folder, build in [(work, meta), (base, before["build"])]:
        require(sha(binary(folder)) == build["driver_sha256"], "wrong driver")
        for name, digest in build["compiled"].items():
            require(sha(folder / name) == digest, "different driver source")
    routes = {}
    for route in ROUTES:
        previous, left = audit(base, route, N)
        current, right = audit(work, route, N)
        require(
            previous == before["routes"][route]["levels"][str(N)], "different baseline"
        )
        require(
            current["input_sha256"] == previous["input_sha256"] and current["complete"],
            "altered input or incomplete",
        )
        routes[route] = dict(
            result_sha256=current["result_sha256"],
            trace_sha256=current["trace_sha256"],
            accepted=current["accepted"],
            attempts=current["attempts"],
            max_force_residual_ratio=current["reassembly"]["maxima"][
                "force_residual_ratio"
            ],
            crossing_audit=trace(work / (route + str(N)), N),
            delta=differences(left, right),
        )
    return dict(
        build_sha256=sha(work / "build.json"),
        baseline_sha256=meta["baseline_sha256"],
        routes=routes,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("base", "work", "output"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    save(args.output, inspect(args.base, args.work))
