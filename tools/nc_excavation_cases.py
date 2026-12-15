"""Generate the archived NC support pattern and separately named controls.

The generic Tet10 refiner preserves literal node sets. A continuous support has
to be named as a matching face trace *before* subdividing the elements.
"""

import argparse
import json
from pathlib import Path

from make_free_contact import make
from refine_surface_support import refine_with_supports
from refine_tet10 import refine

CASES = ("original", "bottom", "supported", "side9", "coarse", "supported-coarse")


def inputs(name, *, half=False, split=True, order=3):
    if name not in CASES:
        raise ValueError("unknown NC support pattern")
    if order not in (3, 4, 5):
        raise ValueError("expected quadrature order 3, 4 or 5")
    mesh, ground, case = make(
        mcc=True, pc=100.0, force=(1.0, 0.5, 0.0), preload_kpa=5.0
    )
    if name in ("bottom", "supported"):
        mesh, _ = refine_with_supports(mesh, ["bottom"])
        if set(mesh["node_sets"]["bottom"]) != {
            i for i, x in enumerate(mesh["nodes"]) if x[2] == 0
        }:
            raise ValueError("bottom trace missing refined support nodes")
    elif name not in ("coarse", "supported-coarse"):
        mesh, _ = refine(mesh)
    mesh["quadrature_order"] = order
    if name in ("supported", "side9", "supported-coarse"):
        # The top-side duplicate of each split interface node stays free.
        cells = [
            e
            for e, r in zip(mesh["tetrahedra10"], mesh["region_ids"], strict=True)
            if r == 1
        ]
        lower = {k for e in cells for k in e}
        for axis, label in enumerate(["lower_x", "lower_y"]):
            mesh["node_sets"][label] = sorted(
                i
                for i in lower
                if mesh["nodes"][i][axis] in [0, 1]
                and i not in mesh["node_sets"]["bottom"]
            )
            case["boundary"]["constraints"].append(
                {
                    "node_set": label,
                    "direction": [float(k == axis) for k in range(3)],
                    "value_m": 0.0,
                }
            )
    case["stages"][2]["initial_increment"] = 1 / (256 if half else 128)
    case["settings"].update(
        minimum_increment=2**-22,
        tangent_perturbation=1e-9,
        maximum_free_dofs=750,
        linear_solver={"method": "dense_lu"},
        mcc_integration="midpoint",
        mcc_midpoint_refinement=True,
        mcc_trial_strain_limit=0.02,
        dense_residual_method="checked_polish",
        mcc_recheck_step=True,
    )
    if split:
        case["settings"]["mcc_split_direction"] = True
    return mesh, ground, case


def write(out, name, *, half=False, split=True, order=3):
    data = inputs(name, half=half, split=split, order=order)
    out.mkdir(parents=True)
    for key, value in zip(("mesh", "ground", "case"), data, strict=True):
        (out / (key + ".json")).write_text(
            json.dumps(value, indent=2), encoding="utf-8"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=CASES)
    parser.add_argument("output", type=Path)
    parser.add_argument("--half", action="store_true")
    parser.add_argument("--without-split", action="store_true")
    parser.add_argument("--order", type=int, choices=(3, 4, 5), default=3)
    args = parser.parse_args()
    write(
        args.output,
        args.name,
        half=args.half,
        split=not args.without_split,
        order=args.order,
    )
