"""Compare completed Tri6 JOINT solutions at common stage endpoints.

The only allowed input difference is joint_system.contact_quadrature.
Integrate each solution on its own points. No point IDs are shared across runs.
"""

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

from export_joint_review import build, checked_mesh, number, require, vector
from joint_reference import Surface


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    data = path.read_bytes()
    return json.loads(data), digest(data)


def comparable(run):
    """Check input identity independently of any file names or chart labels."""
    case = run["case"]
    system = case["joint_system"].copy()
    system.pop("contact_quadrature", None)
    provenance = run["provenance"]
    return {
        "schema": run["schema"],
        "mesh_sha256": provenance["mesh_sha256"],
        "ground_sha256": provenance["ground_sha256"],
        "solver_binary_sha256": provenance["solver_binary_sha256"],
        "case": {**case, "joint_system": system},
        "ground": run["ground"],
    }


def integrate(indices, points, values, states):
    live = [i for i in indices if values[i]["status"] in ("open", "stick", "slip")]
    area = math.fsum(points[i]["weight"] for i in live)
    result = {"active_m2": area}
    for status in ("open", "stick", "slip"):
        result[status + "_m2"] = math.fsum(
            points[i]["weight"] for i in live if values[i]["status"] == status
        )
    if not live:
        return dict(
            result,
            pressure_integral_kn=None,
            accumulated_m3=None,
            signed_m3=None,
            dissipation_kn_m=None,
            mean_pressure_kpa=None,
        )
    weights = [points[i]["weight"] for i in live]
    slips = []
    for i in live:
        state = states[i]
        slip = vector(state["plastic_slip_m"])
        require(
            np.linalg.norm(slip) <= state["accumulated_plastic_slip_m"] + 1e-12,
            "net slip exceeds accumulated slip",
        )
        require(
            number(state["plastic_dissipation_kpa_m"]) >= 0,
            "negative plastic dissipation",
        )
        slips.append(slip)

    def integral(items):
        return math.fsum(w * x for w, x in zip(weights, items, strict=True))

    pressure = integral(values[i]["pressure"] for i in live)
    return dict(
        result,
        pressure_integral_kn=pressure,
        mean_pressure_kpa=pressure / area,
        accumulated_m3=integral(states[i]["accumulated_plastic_slip_m"] for i in live),
        signed_m3=[integral(float(s[k]) for s in slips) for k in range(3)],
        dissipation_kn_m=integral(states[i]["plastic_dissipation_kpa_m"] for i in live),
    )


def hydraulic_metrics(frame, layout, definitions, groups, metrics):
    """Check the face loads independently of point sampling and of contact status."""
    state = frame["state"]
    water = state["joint_water"]
    require(water == frame["joint_results"]["water"], "inconsistent water report")
    sources = {d["id"]: d["water"]["kind"] for d in definitions}
    active = state["active_elements"]
    faces = {}
    for p, value, source, result in zip(
        layout,
        water["physical_pressure_kpa"],
        water["sources"],
        frame["joint_results"]["points"],
        strict=True,
    ):
        require(
            source == sources[p["joint_id"]] and number(value) >= 0,
            "invalid water source or pressure",
        )
        require(
            value == result["hydraulic"]["physical_pore_pressure_kpa"]
            and source == result["hydraulic"]["source"],
            "pressure sample mismatch",
        )
        if not (active[p["owner_a"]] and active[p["owner_b"]]):
            require(value == 0, "pressure on a removed face")
        faces.setdefault((p["joint_id"], p["face_index"]), p)

    # Nodal forces are integrated with a separate rule, once per face.
    # Never multiply the displayed point pressure by the contact weights
    # to reconstruct the actual hydraulic force.
    total = np.zeros((len(state["displacement_m"]), 3))
    side_a = {key: np.zeros(3) for key in groups}
    for p, entries in zip(faces.values(), water["face_nodal_force_a_kn"], strict=True):
        loads = np.array([vector(entry) for entry in entries])
        require(len(loads) == len(p["nodes_a"]), "incomplete water face")
        if not (active[p["owner_a"]] and active[p["owner_b"]]):
            require(not loads.any(), "hydraulic force on a removed face")
        total[p["nodes_a"]] += loads
        total[p["nodes_b"]] -= loads
        side_a[p["joint_id"]] += loads.sum(axis=0)
    stored = np.asarray(water["nodal_load_kn"], dtype=float)
    require(
        stored.shape == (total.size,)
        and np.allclose(stored, total.ravel(), atol=1e-12, rtol=1e-12),
        "water face assembly differs from nodal load",
    )
    for (key, indices), row in zip(groups.items(), metrics, strict=True):
        row["water_force_a_kn"] = side_a[key].tolist()
        capacity = row["active_m2"]
        mean = None
        if capacity:
            mean = (
                math.fsum(
                    layout[i]["weight_m2"] * water["physical_pressure_kpa"][i]
                    for i in indices
                    if frame["joint_results"]["points"][i]["active"]
                )
                / capacity
            )
        row["mean_water_kpa"] = mean
        row["mean_total_kpa"] = (
            None if mean is None else mean + row["mean_pressure_kpa"]
        )


def extract(run, mesh):
    require(__debug__, "run without Python optimization to check the independent trace")
    require(mesh.get("tetrahedra10"), "Tri6 interfaces required")
    system = run["case"]["joint_system"]
    spec = system.get("contact_quadrature") or {"kind": "duffy", "order": 4}
    # Generate the independent surface only. A dense global stiffness or
    # displacement operator would be unnecessary for a result comparison.
    Surface(mesh, system, run["joint_integration_points"])
    review = build(run, mesh)
    points = review["points"]
    groups = {d["id"]: [] for d in system["joints"]}
    for i, point in enumerate(points):
        groups[point["joint"]].append(i)
    require(groups and all(groups.values()), "empty contact")
    frames = []
    for frame, checked in zip(run["frames"], review["frames"], strict=True):
        states = frame["state"]["joints"]["points"]
        values = checked["values"]
        metrics = [integrate(ids, points, values, states) for ids in groups.values()]
        if review["wet"]:
            hydraulic_metrics(
                frame,
                run["joint_integration_points"],
                system["joints"],
                groups,
                metrics,
            )
        frames.append(
            dict(
                name=checked["name"],
                relative_force=checked["relativeForce"],
                metrics=metrics,
            )
        )
    return dict(
        rule=spec,
        default_rule=system.get("contact_quadrature") is None,
        wet=review["wet"],
        points=len(points),
        frames=frames,
    )


def distance(a, b):
    delta = float(np.linalg.norm(a - b))
    ref = float(np.linalg.norm(b))
    require(math.isfinite(delta) and math.isfinite(ref), "invalid difference norm")
    return dict(norm=delta, reference_norm=ref, relative=delta / ref if ref else None)


def differences(run, summary, reference, fixed):
    displacements = []
    originals = []
    for frame, row, base in zip(
        run["frames"], summary["frames"], reference["frames"], strict=True
    ):
        a, b = frame["state"], base["state"]
        require(
            row["name"] == base["name"]
            and a["active_elements"] == b["active_elements"],
            "different stage or active elements",
        )
        u, v = (np.asarray(x["displacement_m"], dtype=float) for x in (a, b))
        displacements.append(u)
        originals.append(v)
        per_node = np.linalg.norm(u - v, axis=1)
        row["max_displacement_difference_m"] = float(per_node.max())
        row["node_index"] = int(per_node.argmax()) if per_node.max() > 0 else None
        if summary["wet"]:
            water_a, water_b = a["joint_water"], b["joint_water"]
            row["same_water_forces"] = all(
                water_a[k] == water_b[k]
                for k in ("face_nodal_force_a_kn", "nodal_load_kn")
            )
            force_a, force_b = (
                np.asarray(field["nodal_load_kn"]).reshape(-1, 3)
                for field in (water_a, water_b)
            )
            row["max_water_force_difference_kn"] = float(
                np.linalg.norm(force_a - force_b, axis=1).max()
            )

    summary["displacement_m"] = distance(np.array(displacements), np.array(originals))
    if summary["wet"]:
        summary["same_water_forces"] = all(
            f["same_water_forces"] for f in summary["frames"]
        )
    summary["signed_integral_m3"] = []
    for i in range(len(summary["frames"][0]["metrics"])):
        pairs = []
        for row, ref in zip(summary["frames"], fixed["frames"], strict=True):
            a, b = (x["metrics"][i]["signed_m3"] for x in (row, ref))
            require((a is None) == (b is None), "different active JOINT history")
            if a is not None:
                pairs.append((a, b))
        entry = distance(*np.asarray(pairs).transpose(1, 0, 2)) if pairs else None
        summary["signed_integral_m3"].append(entry)


def schedule(run):
    """Keep rejected trials and geostatic increments in the comparison."""
    items = []
    for kind, rows in (
        ("geostatic", (run.get("geostatic") or {}).get("attempts", [])),
        ("stage", run["attempts"]),
    ):
        for row in rows:
            start = number(row["progress_from"])
            end = number(row["progress_to"])
            accepted = row["accepted"]
            require(
                type(accepted) is bool and 0 <= start < end <= 1, "invalid increment"
            )
            items.append((kind, row.get("stage"), start, end, accepted))
    return items


def compare(mesh_path, solver, paths):
    require(len(paths) >= 2, "supply a reference and at least one other result")
    reference, refhash = read(paths[0])
    key = comparable(reference)
    mesh = checked_mesh(mesh_path, solver, key["mesh_sha256"])
    series = []
    seen = set()
    baseline = schedule(reference)
    for i, path in enumerate(paths):
        run, sha = (reference, refhash) if not i else read(path)
        require(comparable(run) == key, "solver, mesh, ground or stage inputs differ")
        row = extract(run, mesh)
        trials = schedule(run)
        row["same_schedule"] = trials == baseline
        row["accepted"] = sum(item[-1] for item in trials)
        row["rejected"] = len(trials) - row["accepted"]
        spec = row["rule"]
        identity = (spec["kind"], spec["order"])
        require(identity not in seen, "repeated quadrature rule")
        seen.add(identity)
        differences(run, row, reference, series[0] if series else row)
        series.append(dict(row, filename=path.name, sha256=sha))
    return dict(
        schema="soil-fem-joint-comparison/1",
        mesh_sha256=key["mesh_sha256"],
        solver_binary_sha256=key["solver_binary_sha256"],
        ground_sha256=key["ground_sha256"],
        joints=[d["id"] for d in key["case"]["joint_system"]["joints"]],
        reference=0,
        runs=series,
    )


def export(data, output):
    if output.suffix.lower() == ".html":
        template = (
            Path(__file__)
            .with_name("joint_comparison.html")
            .read_text(encoding="utf-8")
        )
        require(template.count("__COMPARISON__") == 1, "invalid report template")
        encoded = json.dumps(
            data, ensure_ascii=True, allow_nan=False, separators=(",", ":")
        )
        for ch in "<>&":
            encoded = encoded.replace(ch, f"\\u{ord(ch):04x}")
        payload = template.replace("__COMPARISON__", encoded)
    else:
        require(output.suffix.lower() == ".json", "output must end in .html or .json")
        payload = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    with output.open("x", encoding="utf-8", newline="\n") as f:
        f.write(payload)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mesh", required=True, type=Path)
    cli.add_argument(
        "--solver", required=True, type=Path, help="trusted binary for mesh-identity"
    )
    cli.add_argument(
        "--output", required=True, type=Path, help="new .html or .json file"
    )
    cli.add_argument(
        "results", nargs="+", type=Path, help="reference first, followed by comparisons"
    )
    args = cli.parse_args()
    try:
        data = compare(args.mesh, args.solver, args.results)
        export(data, args.output)
    except (
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        AssertionError,
        OverflowError,
        OSError,
        subprocess.CalledProcessError,
    ) as exc:
        print(f"comparison failed: {exc or 'invalid surface layout'}", file=sys.stderr)
        return 2
    print(
        f"{len(data['runs'])} runs, {len(data['joints'])} joints, {len(data['runs'][0]['frames'])} frames"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
