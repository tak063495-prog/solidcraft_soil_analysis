"""Compare paired elastic full-width solutions to independently solved front slabs."""

import argparse
import json

import numpy as np
from depth_elastic import (
    GEOMETRY,
    HERE,
    REFERENCE,
    assemble,
    check,
    load,
    load_reference,
    require,
    slope_mesh,
    solve,
)
from griffiths_half import correspondence, slab
from griffiths_prism import reflect_upper

OUT = HERE / "half-elastic.json"


def study(n):
    geometry = load(GEOMETRY)
    material = load_reference(REFERENCE)["material"]
    half = slab(slope_mesh(geometry, n)[0])
    full = reflect_upper(slope_mesh(geometry, n, 2)[0], pair_quadrature=True)
    a, b = correspondence(half, full)
    v, small = solve(half, material)
    u, reference = solve(full, material)
    k, f, free = assemble(full, material)
    extended = np.empty_like(u)
    extended[a] = v
    extended[b] = v
    residual = (k @ extended.ravel() - f)[free]
    work = float(extended.ravel() @ f)
    difference = np.linalg.norm(extended - u, axis=1)
    error = float(difference.max())
    force = float(np.linalg.norm(residual) / np.linalg.norm(f[free]))
    require(
        error < 1e-11
        and force < 1e-9
        and np.isclose(work, 2 * small["work_kn_m"], rtol=1e-11, atol=1e-14),
        "reflected solution does not reproduce full elastic equilibrium",
    )
    return {
        "full_elements": len(full["tetrahedra"]),
        "front_elements": len(half["tetrahedra"]),
        "front_nodes": len(v),
        "full_nodes": len(u),
        "common_nodes": int((a == b).sum()),
        "front": small,
        "full": reference,
        "max_difference_m": error,
        "reflected_relative_force": force,
        "full_work_kn_m_from_half": work,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = {
        "model": "elastic_only",
        "plastic_verdict": None,
        "levels": [study(1), study(2)],
    }
    if args.check:
        check(load(OUT), result)
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
    for row in result["levels"]:
        print(
            row["full_elements"],
            row["max_difference_m"],
            row["reflected_relative_force"],
        )
