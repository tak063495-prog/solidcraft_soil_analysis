"""Export a standalone offline engineering review of completed dry/wet JOINT frames."""

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from joint_lifecycle import history_ledgers

TEMPLATE = Path(__file__).with_name("joint_review.html")
SCHEMAS = {
    "soil-fem-stage-result/9",
    "soil-fem-stage-result/13",
    "soil-fem-stage-result/15",
}
STATUS = ("open", "stick", "slip")
SOURCES = {"continuous", "soil", "prescribed"}
ENERGIES = {
    "elastic": "elastic_energy",
    "plastic": "plastic_dissipation",
    "numerical": "numerical_dissipation",
    "work": "endpoint_work",
}


def require(value, message):
    if not value:
        raise ValueError(message)


def number(x):
    require(
        type(x) in (float, int) and math.isfinite(x), "nonfinite or nonnumeric field"
    )
    return x


def vector(x):
    require(len(x) == 3, "expected a three-component vector")
    return np.array([number(v) for v in x], dtype=float)


def close(a, b, atol=1e-10):
    require(np.allclose(a, b, atol=atol, rtol=1e-9), "inconsistent JOINT field")


def checked_mesh(path, solver, digest):
    """Use the solver's typed JSON hash, not the file hash or a user label."""
    raw = path.read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        copy = Path(tmp) / "mesh.json"
        copy.write_bytes(raw)
        out = Path(tmp) / "identity.json"
        subprocess.run([solver.resolve(), "mesh-identity", copy, out], check=True)
        identity = json.loads(out.read_bytes())
    require(
        identity["schema"] == "soil-fem-mesh-identity/1"
        and identity["mesh_sha256"] == digest,
        "result and mesh do not match",
    )
    return json.loads(raw)


def layout(run, mesh):
    rows = run["joint_integration_points"]
    require(rows, "result has no JOINT integration points")
    system = run["case"]["joint_system"]
    tol = number(system["geometric_tolerance_m"])
    ids = {j["id"] for j in system["joints"]}
    xyz = None if mesh is None else np.asarray(mesh["nodes"], dtype=float)
    points = []
    faces = {}
    for row in rows:
        p = vector(row["position_m"])
        normal = vector(row["normal"])
        close(normal @ normal, 1.0)
        require(
            type(row["face_index"]) is int and row["face_index"] >= 0,
            "invalid face index",
        )
        area = number(row["weight_m2"])
        ident = row["joint_id"]
        require(
            isinstance(ident, str) and ident in ids and area > 0,
            "invalid point ID or area",
        )
        shape = np.asarray([number(x) for x in row["shape"]])
        require(len(shape) in (3, 6), "expected Tri3 or Tri6")
        close(shape.sum(), 1.0)
        for side in ("a", "b"):
            nodes = row["nodes_" + side]
            require(
                len(nodes) == len(shape)
                and all(type(i) is int and i >= 0 for i in nodes)
                and len(set(nodes)) == len(nodes),
                "invalid face connectivity",
            )
            if xyz is not None:
                require(max(nodes) < len(xyz), "missing node")
                require(
                    np.linalg.norm(shape @ xyz[nodes] - p) <= tol + 1e-12,
                    "point outside declared face",
                )
        if xyz is not None:
            nodes = row["nodes_a"]
            key = (ident, tuple(nodes))
            if key not in faces:
                # Tri6 has the three edge midpoints after the vertices. Draw a
                # quadratic trace, retaining the original, undeformed geometry.
                border = []
                for a, b in [(0, 1), (1, 2), (2, 0)]:
                    x, y = xyz[nodes[a]], xyz[nodes[b]]
                    border.append(x.tolist())
                    if len(nodes) == 6:
                        m = xyz[nodes[a + 3]]
                        for t in (0.25, 0.5, 0.75):
                            border.append(
                                (
                                    (1 - t) * (1 - 2 * t) * x
                                    + t * (2 * t - 1) * y
                                    + 4 * t * (1 - t) * m
                                ).tolist()
                            )
                faces[key] = {"joint": ident, "outline": border}
        points.append(
            {
                "joint": ident,
                "face": row["face_index"],
                "xyz": p.tolist(),
                "weight": area,
                "owners": [row["owner_a"], row["owner_b"]],
            }
        )
    return points, list(faces.values())


def sample(row, state, record, displacement, active, wet, material, life=None):
    """Archived points are never represented as current pressure or slip."""
    enabled = record["active"]
    require(
        type(enabled) is bool and state["status"] in STATUS, "invalid contact status"
    )
    for side in ("a", "b"):
        owner = row["owner_" + side]
        require(type(owner) is int and 0 <= owner < len(active), "missing owner")
        require(
            max(row["nodes_" + side]) < len(displacement), "missing face displacement"
        )
        if enabled:
            require(active[owner] is True, "active point on a removed element")
    both = active[row["owner_a"]] and active[row["owner_b"]]
    info = {}
    if life is not None and life["policy"] is not None:
        info = {
            "generation": life["generation"],
            "policy": life["policy"],
            "archived": len(life["archived"]),
        }
    if not enabled:
        tied = life is not None and life["tied"] and both
        return dict(status="tied" if tied else "inactive", **info)
    shape = np.asarray(row["shape"])
    jump = shape @ (displacement[row["nodes_b"]] - displacement[row["nodes_a"]])
    close(vector(state["jump_m"]), jump)
    normal = vector(row["normal"])
    close(vector(state["normal"]), normal)
    birth = state.get("birth")
    elastic_origin = np.zeros(3) if birth is None else vector(birth["elastic_offset_m"])
    close(number(record["gap_m"]), (jump - elastic_origin) @ normal)
    if birth is not None:
        close(
            record["gap_m"],
            (jump - vector(record["contact_reference_offset_m"])) @ normal,
        )
        # Show the installed preload separately from subsequent equilibrium.
        preload = vector(birth["initial_traction_kpa"])
        inherited = -float(preload @ normal)
        inherited_shear = preload + inherited * normal
        close(
            vector(birth["jump_m"]) - elastic_origin,
            inherited_shear / number(material["tangential_stiffness_kpa_m"])
            - inherited * normal / number(material["normal_stiffness_kpa_m"]),
        )
        info.update(
            initialPressure=inherited,
            initialShear=float(np.linalg.norm(inherited_shear)),
        )
    pressure = number(record["normal_pressure_kpa"])
    opening = number(record["opening_m"])
    shear = vector(record["shear_traction_kpa"])
    close(opening, max(0.0, number(record["gap_m"])))
    close(vector(state["traction_kpa"]), shear - pressure * normal, 1e-8)
    close(shear @ normal, 0.0, 1e-8)
    stiffness = number(material["normal_stiffness_kpa_m"])
    mu = number(material["friction_coefficient"])
    require(stiffness > 0 and mu >= 0, "invalid contact material")
    close(pressure, max(0.0, -record["gap_m"] * stiffness), 1e-8)
    require(
        np.linalg.norm(shear) <= mu * pressure + 1e-8 * (1.0 + pressure),
        "traction exceeds friction limit",
    )
    accumulated = number(state["accumulated_plastic_slip_m"])
    require(
        min(pressure, opening, accumulated) >= 0,
        "negative pressure, opening, or accumulated slip",
    )
    values = {
        **info,
        "status": state["status"],
        "pressure": pressure,
        "shear": float(np.linalg.norm(shear)),
        "opening": opening * 1000,
        "slip": accumulated * 1000,
        "gap": record["gap_m"] * 1000,
    }
    if wet:
        h = record["hydraulic"]
        require(h["source"] in SOURCES, "unrecognized water source")
        water = number(h["physical_pore_pressure_kpa"])
        total = number(h["total_normal_pressure_kpa"])
        close(pressure, number(h["effective_contact_pressure_kpa"]))
        close(total, pressure + water)
        close(number(h["friction_limit_kpa"]), mu * pressure, 1e-8)
        values.update(
            water=water,
            total=total,
            limit=number(h["friction_limit_kpa"]),
            source=h["source"],
        )
    else:
        require(record.get("hydraulic") is None, "unexpected hydraulic field")
    return values


def has_energies(frame):
    report = frame["joint_results"]
    if any(key + "_kn_m" in report for key in ENERGIES.values()):
        return True
    if any("elastic_energy_kpa_m" in row for row in report["points"]):
        return True
    return any(
        key + "_kpa_m" in state
        for state in frame["state"]["joints"]["points"]
        for key in ("plastic_dissipation", "numerical_dissipation", "endpoint_work")
    )


def energies(state, record, material, value, previous):
    """Return active-point energies in J/m², retaining installed spring energy."""
    fields = {
        name: number((record if name == "elastic" else state).get(key + "_kpa_m"))
        for name, key in ENERGIES.items()
    }
    kn = number(material["normal_stiffness_kpa_m"])
    kt = number(material["tangential_stiffness_kpa_m"])
    require(kt > 0 and kn > 0, "invalid energy stiffness")
    close(
        fields["elastic"],
        value["pressure"] ** 2 / (2 * kn) + value["shear"] ** 2 / (2 * kt),
    )
    installed = 0.0
    if state.get("birth") is not None:
        installed = number(state["birth"].get("initial_energy_kpa_m"))
        close(
            installed,
            value["initialPressure"] ** 2 / (2 * kn)
            + value["initialShear"] ** 2 / (2 * kt),
        )
    require(
        min(installed, fields["elastic"], fields["plastic"], fields["numerical"]) >= 0,
        "negative joint energy or dissipation",
    )
    # Match JointLaw::validate_state. Endpoint work can be negative on unloading.
    total = fields["elastic"] + fields["plastic"] + fields["numerical"]
    work = fields["work"]
    require(
        math.isfinite(total)
        and abs(total - installed - work) <= 1e-8 * (1 + abs(total) + abs(work)),
        "inconsistent joint work balance",
    )
    densities = {key: number(x * 1000) for key, x in fields.items()}
    densities["installed"] = number(installed * 1000)
    if (
        previous
        and "plastic" in previous
        and previous.get("generation") == value.get("generation")
    ):
        require(
            all(densities[key] >= previous[key] for key in ("plastic", "numerical")),
            "decreasing joint dissipation within a generation",
        )
    return densities


def check_totals(points, samples, report):
    for name, key in ENERGIES.items():
        terms = [
            v[name] * p["weight"] / 1000
            for p, v in zip(points, samples, strict=True)
            if name in v
        ]
        recorded = number(report.get(key + "_kn_m"))
        require(
            math.isclose(
                math.fsum(terms),
                recorded,
                rel_tol=1e-10,
                abs_tol=1e-13 * math.fsum(map(abs, terms)),
            ),
            "inconsistent integrated " + key,
        )


def build(run, mesh=None):
    require(
        run["schema"] in SCHEMAS and run["complete"] is True,
        "requires a completed JOINT stage result (/9, /13 or /15)",
    )
    require(
        re.fullmatch(r"[0-9a-f]{64}", run["provenance"]["mesh_sha256"]),
        "invalid mesh hash",
    )
    frames = run["frames"]
    require(len(frames) == len(run["case"]["stages"]) + 1, "incomplete frame history")
    points, faces = layout(run, mesh)
    definitions = run["case"]["joint_system"]["joints"]
    with_birth = run["schema"].endswith("/15")
    require(
        with_birth == any(d.get("birth_policy") is not None for d in definitions),
        "inconsistent birth schema",
    )
    water = {d["id"]: d.get("water") is not None for d in definitions}
    sources = {d["id"]: (d.get("water") or {}).get("kind") for d in definitions}
    wet = any(water.values())
    require(
        all(v == wet for v in water.values())
        and (with_birth or wet == run["schema"].endswith("/13")),
        "inconsistent hydraulic schema",
    )
    materials = {j["id"]: j["material"] for j in definitions}
    require(len(materials) == len(definitions), "duplicate joint")
    rows = run["joint_integration_points"]
    ledgers_by_frame = history_ledgers(run) if with_birth else None
    # Legacy extracts without any work fields remain viewable. A partial set
    # cannot support a consistent energy balance across consecutive frames.
    energy = any(map(has_energies, frames))
    history = []
    for i, frame in enumerate(frames):
        state = frame["state"]
        name = frame["name"]
        require(
            isinstance(name, str)
            and (not i or name == run["case"]["stages"][i - 1]["name"]),
            "frame order differs from case",
        )
        report = frame["joint_results"]
        u = np.asarray(state["displacement_m"], dtype=float)
        require(
            u.ndim == 2 and u.shape[1] == 3 and np.isfinite(u).all(),
            "bad nodal displacements",
        )
        if mesh is not None:
            require(
                len(mesh["nodes"]) == len(u)
                and len(mesh["tetrahedra"]) == len(state["active_elements"]),
                "mesh dimensions changed",
            )
        ledgers = ledgers_by_frame[i] if with_birth else [None] * len(rows)
        samples = []
        for j, (row, s, r) in enumerate(
            zip(rows, state["joints"]["points"], report["points"], strict=True)
        ):
            require(
                type(r["index"]) is int and r["index"] == j,
                "reordered integration point",
            )
            current = sample(
                row,
                s,
                r,
                u,
                state["active_elements"],
                wet,
                materials[row["joint_id"]],
                ledgers[j],
            )
            if "source" in current:
                require(
                    current["source"] == sources[row["joint_id"]],
                    "water source differs from joint",
                )
            if energy and r["active"]:
                previous = history[-1]["values"][j] if history else None
                current.update(
                    energies(s, r, materials[row["joint_id"]], current, previous)
                )
            samples.append(current)
        if energy:
            check_totals(points, samples, report)
        history.append(
            {
                "name": name,
                "values": samples,
                "relativeForce": number(frame["relative_force_residual"]),
            }
        )
    return {
        "points": points,
        "faces": faces,
        "frames": history,
        "wet": wet,
        "birth": with_birth,
        "energy": energy,
        "schema": run["schema"],
        "meshHash": run["provenance"]["mesh_sha256"],
    }


def export(result, output, mesh=None, solver=None):
    require((mesh is None) == (solver is None), "supply --mesh and --solver together")
    raw = result.read_bytes()
    run = json.loads(raw)
    geometry = (
        None
        if mesh is None
        else checked_mesh(mesh, solver, run["provenance"]["mesh_sha256"])
    )
    data = build(run, geometry)
    data.update(filename=result.name, sha256=hashlib.sha256(raw).hexdigest())
    text = (
        json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
    )
    html = TEMPLATE.read_text(encoding="utf-8")
    require(html.count("__JOINT_RESULT__") == 1, "invalid review template")
    content = html.replace("__JOINT_RESULT__", text)
    with output.open("x", encoding="utf-8", newline="\n") as f:
        f.write(content)
    return len(data["points"]), len(data["frames"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("result", type=Path)
    cli.add_argument("output", type=Path, help="new standalone HTML file")
    cli.add_argument(
        "--mesh", type=Path, help="original mesh, for contact face outlines"
    )
    cli.add_argument(
        "--solver", type=Path, help="trusted soil-fem-3d executable for mesh-identity"
    )
    args = cli.parse_args()
    try:
        points, frames = export(args.result, args.output, args.mesh, args.solver)
    except (
        ValueError,
        ZeroDivisionError,
        TypeError,
        KeyError,
        IndexError,
        OverflowError,
        OSError,
        subprocess.CalledProcessError,
    ) as exc:
        print(f"JOINT review failed: {exc}", file=sys.stderr)
        return 2
    print(f"{points} JOINT points, {frames} frames: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
