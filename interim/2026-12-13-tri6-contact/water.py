"""Measure hydraulic invariance and check an affine Darcy field on the split unit cube."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from restart import canonical, load, require, sha
from series import ROOT, check_equal, extract_case, solve_case

PAIR = ("symmetric-4", "legacy-4")
GROUPS = {
    group: PAIR
    for group in ("column", "flow", "soil", "prescribed", "mcc", "drymc", "drymcc")
}
GROUPS["affine"] = ("symmetric-12", "legacy-4", "symmetric-4", "duffy-12")
GROUPS["combined"] = GROUPS["affine"]
# Positive pore pressure in kPa. None denotes the spatially varying field.
PRESSURES = {
    "column": [2.5, 5, 5, 0],
    "flow": [2.5, 65 / 3, 65 / 3, 5],
    "soil": [2.5, 15, 15, 5],
    "prescribed": [2.5, 2.5, 2.5, 5],
    "mcc": [2.5] * 7,
    "affine": [2.5, None, None, 5],
    "combined": [2.5] + [None] * 7 + [5],
}


def setting(group, name):
    if group == "combined":
        from series import setting as contact_case

        mesh, ground, case = contact_case("wet", name)
        stages = setting("affine", name)[2]["stages"]
        case["stages"] = [stages[0], *case["stages"], stages[-1]]
        return mesh, ground, case
    wet = group in PRESSURES
    model = "mcc" if group.endswith("mcc") else "mc"
    tag = "joint-water-" if wet else "joint-"
    stages = {"affine": "flow", "mcc": "cycle"}.get(group, group) if wet else "column"
    mesh, ground, source = [
        ROOT / "examples" / (s + ".json")
        for s in (
            tag + "column-tet10-mesh",
            "ground-" + tag + model,
            "stages-" + tag + stages,
        )
    ]
    case = load(source)
    if group == "affine":
        flow = case["stages"][0]["flow"]
        for h in flow["heads"]:
            h["gradient"] = [0.16, -0.10, 0.0]
        for f in flow["materials"]:
            f["hydraulic_conductivity_m_s"] = [
                [0.0001, 0.0, -0.000016],
                [0.0, 0.0001, 0.00001],
                [-0.000016, 0.00001, 0.00010356],
            ]
    kind, order = name.split("-")
    if kind != "legacy":
        case["joint_system"]["contact_quadrature"] = {"kind": kind, "order": int(order)}
    return mesh, ground, case


def error(values, target, tolerance, label):
    x, y = (np.asarray(z, dtype=float) for z in (values, target))
    require(x.shape == y.shape, f"{label} size")
    diff = float(np.max(np.abs(x - y)))
    require(math.isfinite(diff) and diff < tolerance, f"{label} error {diff}")
    return diff


def pressure(xyz, constant=None):
    x, y, _ = xyz.T
    return 20 + 1.6 * x - y if constant is None else np.full(len(x), constant)


def darcy(nodes, samples):
    xyz = np.asarray(samples["points"], dtype=float)
    require(xyz.shape == (324, 11) and nodes.shape == (54, 3), "Darcy layout")
    positions = xyz[:, :3]
    psi = pressure(positions) / 10
    return {
        "node_head_m": error(
            samples["head_m"], nodes[:, 2] + pressure(nodes) / 10, 1e-8, "nodal head"
        ),
        "gp_head_m": error(xyz[:, 3], positions[:, 2] + psi, 1e-8, "point head"),
        "gp_pressure_head_m": error(xyz[:, 4], psi, 1e-8, "pressure head"),
        "gradient": error(
            xyz[:, 5:8], np.tile([0.16, -0.10, 1.0], (324, 1)), 1e-8, "gradient"
        ),
        "flux_m_s": error(
            xyz[:, 8:], np.tile([0, 0, -1e-4], (324, 1)), 1e-12, "Darcy flux"
        ),
        "pore_kpa": error(samples["pore_kpa"], 10 * psi, 1e-8, "pore pressure"),
    }


def face_load(nodes, indices, constant):
    # Exact moments of N_i p on one half of the unit square. N_i are
    # quadratic barycentric functions, p is affine. A-side normal is +Z.
    xyz = nodes[indices]
    require(xyz.shape == (6, 3) and np.all(xyz[:, 2] == 0.5), "wrong contact surface")
    a, b, c = xyz[:3]
    require(
        np.array_equal(np.cross(b - a, c - a), [0, 0, 1]), "face orientation or area"
    )
    require(
        np.array_equal(xyz[3:], [(a + b) / 2, (b + c) / 2, (c + a) / 2]),
        "wrong midpoints",
    )
    p = pressure(xyz[:3], constant)
    forces = np.zeros((6, 3))
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        forces[i, 2] = -0.5 * (2 * p[i] - p[j] - p[k]) / 60
        forces[i + 3, 2] = -0.5 * (2 * p[i] + 2 * p[j] + p[k]) / 15
    return forces


def loads(nodes, boundary, constant=None):
    total = np.zeros_like(nodes, dtype=float)
    exact = []
    require(len(boundary["sides"]) == 2, "expected two Tri6 faces")
    for a, b in boundary["sides"]:
        require(np.array_equal(nodes[a], nodes[b]), "water sides are not coincident")
        forces = face_load(nodes, a, constant)
        exact.append(forces)
        total[a] += forces
        total[b] -= forces
    faces = np.array(boundary["faces_kn"])
    face_error = error(faces, exact, 1e-9, "consistent face load")
    nodal_error = error(
        boundary["nodal_kn"], total.ravel(), 1e-9, "nodal pressure load"
    )
    resultant = faces.sum(axis=(0, 1))
    goal = 20.3 if constant is None else constant
    error(resultant, [0, 0, -goal], 1e-9, "water resultant")
    return {
        "face_kn": face_error,
        "nodal_kn": nodal_error,
        "resultant_a_kn": resultant.tolist(),
    }


def contact(samples, count, constant=None):
    values = np.asarray(samples)
    require(values.shape == (count, 5), "contact count")
    xyzw = values[:, :4]
    xy = xyzw[:, :2]
    require(np.all((xy > 0) & (xy < 1)) and np.all(xyzw[:, 3] > 0), "point domain")
    error(xyzw[:, 2], np.full(count, 0.5), 1e-12, "contact elevation")
    error(xyzw[:, 3].sum(), 1.0, 1e-12, "contact area")
    diff = error(
        values[:, 4], pressure(xyzw[:, :3], constant), 1e-8, "contact pressure"
    )
    mean = math.fsum(xyzw[:, 3] * values[:, 4])
    error(mean, 20.3 if constant is None else constant, 1e-8, "mean contact pressure")
    return {"pressure_kpa": diff, "mean_kpa": mean}


def inspect_water(run, group, nodes, count, kept):
    layout = run["joint_integration_points"]
    source = group if group in ("soil", "prescribed") else "continuous"
    sides = {}
    for pt in layout:
        index = pt["face_index"]
        side = [pt["nodes_a"], pt["nodes_b"]]
        require(sides.setdefault(index, side) == side, "inconsistent face topology")
        error(pt["normal"], [0, 0, 1], 1e-12, "normal")
    flow = run.get("flow_audits", [])
    require(
        len(flow) == int(group in ("affine", "combined", "flow", "prescribed", "soil")),
        "flow stages",
    )
    if group in ("affine", "combined"):
        field = flow[0]["joint_flow"]["original_field"]
        require(field["defined_nodes"] == [True] * len(nodes), "missing hydraulic node")
        kept["darcy"] = {
            "head_m": field["head_m"],
            "points": [
                [
                    *p["position_m"],
                    p["head_m"],
                    p["pressure_head_m"],
                    *p["head_gradient"],
                    *p["darcy_flux_m_s"],
                ]
                for p in flow[0]["solution"]["points"]
            ],
            "pore_kpa": run["frames"][1]["state"]["pore_pressure_kpa"],
        }
        kept["errors"] = darcy(nodes, kept["darcy"])
    stages = []
    fields = []
    for frame, value in zip(run["frames"], PRESSURES[group], strict=True):
        water = frame["state"]["joint_water"]
        require(
            water == frame["joint_results"]["water"]
            and water["sources"] == [source] * count,
            "pressure source",
        )
        samples = [
            [*p["position_m"], p["weight_m2"], pressure]
            for p, pressure in zip(layout, water["physical_pressure_kpa"], strict=True)
        ]
        boundary = {
            "sides": list(sides.values()),
            "faces_kn": water["face_nodal_force_a_kn"],
            "nodal_kn": water["nodal_load_kn"],
        }
        if value is None:
            require(
                kept.setdefault("boundary", boundary) == boundary,
                "force changed under mechanical loading",
            )
            require(
                kept.setdefault("samples", samples) == samples,
                "trace changed under mechanical loading",
            )
            require(
                kept["darcy"]["pore_kpa"] == frame["state"]["pore_pressure_kpa"],
                "pore field changed",
            )
        fields.append(boundary)
        stages.append(
            dict(**contact(samples, count, value), **loads(nodes, boundary, value))
        )
    return {
        "stages": stages,
        "flow_sha256": hashlib.sha256(canonical(flow)).hexdigest() if flow else None,
        "loads_sha256": hashlib.sha256(canonical(fields)).hexdigest(),
    }


def summarize(folder, solver):
    binary = sha(solver)
    data = {"solver_sha256": binary, "cases": {}, "affine": {}}
    for group, names in GROUPS.items():
        shared = {}
        for name in names:
            label = group + "-" + name
            dest = folder / label
            inputs = setting(group, name)
            row = extract_case(dest, group, name, binary, inputs)
            kind, order = name.split("-")
            require(
                row["points"] == int(order) ** 2 * (6 if kind == "symmetric" else 2),
                "point count",
            )
            run = load(dest / "stage-results.json")
            if group in PRESSURES:
                kept = {}
                metrics = inspect_water(
                    run,
                    group,
                    np.asarray(load(inputs[0])["nodes"]),
                    row["points"],
                    kept,
                )
                for key in ("loads_sha256", "flow_sha256"):
                    require(
                        shared.setdefault(key, metrics[key]) == metrics[key],
                        f"{label} changed {key}",
                    )
                row.update(metrics)
                if group in ("affine", "combined"):
                    for key in ("darcy", "boundary", "errors"):
                        require(
                            data["affine"].setdefault(key, kept[key]) == kept[key], key
                        )
                    samples = data["affine"].setdefault("samples", {})
                    require(
                        samples.setdefault(name, kept["samples"]) == kept["samples"],
                        "trace changed between cycles",
                    )
            else:
                require(
                    row["frames"] == 7
                    and all(not f["state"].get("joint_water") for f in run["frames"]),
                    "dry control",
                )
            data["cases"][label] = row
    require(sha(solver) == binary, "binary changed")
    return data


if __name__ == "__main__":
    require(__debug__, "Python assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--existing", action="store_true")
    cli.add_argument("--reference", type=Path)
    cli.add_argument(
        "--output", type=Path, help="new summary (default: FOLDER/water.json)"
    )
    args = cli.parse_args()
    folder = args.folder.resolve()
    solver = args.solver.resolve()
    if not args.existing:
        folder.mkdir(parents=True, exist_ok=False)
        for group, names in GROUPS.items():
            for name in names:
                solve_case(solver, folder / (group + "-" + name), setting(group, name))
    data = summarize(folder, solver)
    if args.reference:
        ref = load(args.reference)
        check_equal(data, ref)
        require(data["affine"] == ref["affine"], "changed affine solution")
    with (args.output or folder / "water.json").open("x", newline="\n") as f:
        print(json.dumps(data, allow_nan=False, indent=1), file=f)
