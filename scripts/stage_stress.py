"""Verified stress paths at individual soil integration points of a stage job."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
from pathlib import Path

import meshio
import numpy as np

if __package__:
    from . import stage_review as review
else:
    import stage_review as review

require = review.require
SCHEMA = "soil-fem-stage-stress/1"
EFFECTIVE = "effective_stress_compression_positive_kpa"
TOTAL = "total_stress_compression_positive_kpa"
PORE = "pore_pressure_kpa"
COLUMNS = [
    "material_id",
    "p_effective_kpa",
    "q_kpa",
    "pore_pressure_kpa",
    "p_total_kpa",
    "sigma_1_effective_kpa",
    "sigma_2_effective_kpa",
    "sigma_3_effective_kpa",
    "sigma_zz_effective_kpa",
    "sigma_zz_total_kpa",
    "void_ratio",
    "sigma_xx_effective_kpa",
    "sigma_yy_effective_kpa",
    "tau_xy_kpa",
    "tau_yz_kpa",
    "tau_zx_kpa",
]
HEADER = [
    "frame_index",
    "point_id",
    "element_id",
    "local_index",
    "region_id",
    "x_m",
    "y_m",
    "z_m",
    "weight_m3",
    "active",
    *COLUMNS,
]


def invariants(stress):
    """Return p', q and compression-positive principal stresses (descending)."""
    s = np.asarray(stress, dtype=float)
    require(s.ndim == 2 and s.shape[1] == 6 and np.isfinite(s).all(), "invalid stress")
    x, y, z, xy, yz, zx = s.T
    a = np.empty((len(s), 3, 3))
    a[:, 0, 0], a[:, 1, 1], a[:, 2, 2] = x, y, z
    a[:, 0, 1] = a[:, 1, 0] = xy
    a[:, 1, 2] = a[:, 2, 1] = yz
    a[:, 2, 0] = a[:, 0, 2] = zx
    p = (x + y + z) / 3
    # Difference form avoids subtracting two large invariants near isotropy.
    q = np.sqrt(
        0.5 * ((x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2) + 3 * (xy**2 + yz**2 + zx**2)
    )
    principal = np.linalg.eigvalsh(a)[:, ::-1]
    values = np.column_stack([p, q, principal])
    require(np.isfinite(values).all(), "invalid invariant")
    return values


def match(actual, expected, label):
    a, b = np.asarray(actual), np.asarray(expected)
    require(
        a.shape == b.shape
        and np.allclose(a, b, rtol=1e-12, atol=1e-12, equal_nan=False),
        "VTU mismatch: " + label,
    )


def indices(values, expected, label):
    a = np.asarray(values)
    require(
        a.dtype.kind in "iu" and np.array_equal(a, expected), "VTU mismatch: " + label
    )


def verify_export(
    folder,
    index,
    version,
    regions,
    points,
    active,
    stresses,
    materials,
    void,
    pressure,
    structure,
):
    ids = np.flatnonzero(active)
    owners = [points[i]["element_index"] for i in ids]
    v = meshio.read(folder / f"stage-{index:03}.vtu")
    require(
        len(v.cells) == 1 and v.cells[0].type in ("tetra", "tetra10"),
        "tetrahedral VTU required",
    )
    cells = {key: block[0] for key, block in v.cell_data.items()}
    elements, mapping = np.unique(owners, return_inverse=True)
    indices(cells["original_element_id"], elements, "active element set")
    indices(cells["region_id"], np.asarray(regions)[elements], "regions")
    indices(cells["material_id"][mapping], materials, "cell materials")
    if version == 1:
        # /1 has one point per Tet4 and a cell-only VTU.
        require(
            len(v.cells) == 1 and v.cells[0].type == "tetra", "legacy Tet4 required"
        )
        data = cells
    else:
        v = meshio.read(folder / f"integration-points-{index:03}.vtu")
        data = v.point_data
        indices(data["integration_point_id"], ids, "point IDs")
        match(v.points, [points[i]["position_m"] for i in ids], "positions")
        match(
            data["integration_weight_m3"],
            [points[i]["weight_m3"] for i in ids],
            "weights",
        )
        match(data[PORE], pressure, "pore pressure")
        if version in (13, 14) or "material_stress_reference" in data:
            indices(
                data["material_stress_reference"],
                structure.astype(int),
                "stress reference",
            )
    indices(data["original_element_id"], owners, "element IDs")
    if version >= 5 or "material_id" in data:
        indices(data["material_id"], materials, "material IDs")
    match(data[EFFECTIVE], stresses, "effective stress")
    match(data["void_ratio"], void, "void ratio")
    if version != 1:
        total = stresses.copy()
        total[:, :3] += pressure[:, None]
        match(data[TOTAL], total, "total stress")


def pressures(state, initial, positions, structure):
    level = state.get("hydrostatic_water_level_m", initial["water_level_m"])
    raw = state.get(PORE)
    if raw is None:
        p = (
            np.zeros(len(positions))
            if level is None
            else np.maximum(level - positions[:, 2], 0)
            * initial["water_unit_weight_kn_m3"]
        )
        p[structure] = 0
    else:
        p = np.asarray(raw, dtype=float)
    require(p.shape == (len(positions),) and np.isfinite(p).all(), "invalid pore field")
    require(np.all(p[structure] == 0), "pore pressure in total-stress body")
    return p


def point_layout(run, mesh, region):
    points = run["integration_points"]
    cells = mesh.get("tetrahedra10") or mesh["tetrahedra"]
    ids = mesh["region_ids"]
    bodies = {r["id"]: r["body"] for r in mesh["regions"]}
    structures = set(
        (run["case"].get("joint_system") or {}).get("structure_bodies", [])
    )
    require(
        len(ids) == len(cells)
        and all(i in bodies for i in ids)
        and structures <= set(bodies.values()),
        "invalid region inventory",
    )
    owners, metadata, excluded = [], [], []
    counts = [0] * len(cells)
    for i, point in enumerate(points):
        e = point["element_index"]
        local = point["local_index"]
        require(
            type(e) is int
            and 0 <= e < len(cells)
            and type(local) is int
            and local == counts[e],
            "invalid integration layout",
        )
        counts[e] += 1
        xyz = point["position_m"]
        w = point["weight_m3"]
        require(
            len(xyz) == 3
            and all(math.isfinite(v) for v in xyz)
            and math.isfinite(w)
            and w > 0,
            "invalid position or weight",
        )
        owners.append(e)
        excluded.append(bodies[ids[e]] in structures)
        if not excluded[-1] and region in (None, ids[e]):
            metadata.append([i, e, local, ids[e], *xyz, w])
    require(
        all(counts) and metadata and (region is None or type(region) is int),
        "no soil points in selected region or missing integration points",
    )
    if run["schema"] == "soil-fem-stage-result/1":
        require(
            owners == list(range(len(cells))) and all(len(c) == 4 for c in cells),
            "legacy point inventory",
        )
    return metadata, np.array(owners), np.array(excluded)


def extract(run, mesh, folder, source, region=None):
    require(
        re.fullmatch(r"soil-fem-stage-result/(?:[1-9]|1[0-5])", run["schema"])
        and run["complete"] is True,
        "expected completed displacement stages",
    )
    frames = run["frames"]
    stages = run["case"]["stages"]
    require(
        len(frames) == 1 + len(stages) and frames[-1]["state"] == run["last_committed"],
        "incomplete history",
    )
    initial = run["ground"]["initialization"]
    points = run["integration_points"]
    locations = np.asarray([p["position_m"] for p in points], float)
    metadata, owners, exclude = point_layout(run, mesh, region)
    legacy = run["schema"] == "soil-fem-stage-result/1"
    output = []
    for i, frame in enumerate(frames):
        s = frame["state"]
        stage = stages[i - 1] if i else {"kind": "initial"}
        require(
            s["stage_index"] == i
            and (
                not i or (s["stage_progress"] == 1 and frame["name"] == stage["name"])
            ),
            "stage order",
        )
        mask = np.asarray(s["active_elements"])
        require(
            mask.dtype.kind == "b"
            and mask.shape == (len(mesh["region_ids"]),)
            and mask.any(),
            "bad active set",
        )
        active = mask[owners]
        raw = s["material_states"]
        materials = s.get("element_material_ids") or mesh["material_ids"]
        require(
            len(raw) == len(points) and len(materials) == len(mask), "material count"
        )
        data = [r for r, valid in zip(raw, active, strict=True) if valid]
        stress = np.array([r[EFFECTIVE] for r in data], float)
        void = np.array([r["void_ratio"] for r in data], float)
        require(np.isfinite(void).all(), "invalid void ratio")
        water = pressures(s, initial, locations, exclude)[active]
        mids = np.asarray(materials)[owners[active]]
        require(mids.dtype.kind in "iu", "material IDs")
        values = invariants(stress)
        verify_export(
            folder,
            i,
            int(run["schema"].split("/")[-1]),
            mesh["region_ids"],
            points,
            active,
            stress,
            mids,
            void,
            water,
            exclude[active],
        )
        # Join by the persistent point ID. Never carry values through DEATH.
        offsets = np.cumsum(active) - 1
        rows = []
        for point in metadata:
            j = point[0]
            if not active[j]:
                rows.append(None)
                continue
            k = offsets[j]
            p, q, s1, s2, s3 = values[k]
            x, y, z, xy, yz, zx = stress[k]
            u = water[k]
            rows.append(
                [
                    int(mids[k]),
                    p,
                    q,
                    u,
                    p + u,
                    s1,
                    s2,
                    s3,
                    z,
                    z + u,
                    void[k],
                    x,
                    y,
                    xy,
                    yz,
                    zx,
                ]
            )
        output.append({"name": frame["name"], "kind": stage["kind"], "values": rows})
    require(
        any(any(r is not None for r in f["values"]) for f in output),
        "no active soil histories",
    )
    return {
        "schema": SCHEMA,
        "source": source,
        "region": region,
        "excluded_structural_points": int(sum(exclude)),
        "legacy": legacy,
        "header": HEADER,
        "points": metadata,
        "frames": output,
    }


MCC_SCHEMA = "soil-fem-stage-mcc/1"
PC = "preconsolidation_pressure_kpa"
PLASTIC = "plastic_strain_compression_positive"
MCC_COLUMNS = [
    "material_id",
    "p_effective_kpa",
    "q_kpa",
    PC,
    "critical_state_m",
    "normalized_yield",
    "plastic_volumetric_strain_compression_positive",
    "void_ratio",
    "pore_pressure_kpa",
]


def mcc_state(row, material, state):
    """Use the same normalization and admissibility limit as src/mcc.rs."""
    mid, p, q, u = row[:4]
    e = row[COLUMNS.index("void_ratio")]
    pc = state[PC]
    m = material["critical_state_m"]
    plastic = np.asarray(state[PLASTIC], dtype=float)
    require(
        all(math.isfinite(x) and x > 0 for x in (p, pc, m, e))
        and math.isfinite(q)
        and q >= 0
        and plastic.shape == (6,)
        and np.isfinite(plastic).all(),
        "invalid MCC state",
    )
    ratio = p / pc
    f = (q / pc) ** 2 / m**2 + ratio * (ratio - 1)
    require(math.isfinite(f) and f <= 1e-8, "outside MCC yield surface")
    return [mid, p, q, pc, m, f, math.fsum(plastic[:3]), e, u]


def mcc_history(data, run, folder):
    require(not data["legacy"], "MCC requires integration-point VTUs")
    materials = run["ground"]["materials"]
    models = {m["id"]: m.get("mcc") for m in materials}
    require(len(models) == len(materials), "duplicate material")
    frames = []
    keep = set()
    for i, frame in enumerate(data["frames"]):
        state = run["frames"][i]["state"]
        points = state["material_states"]
        vtu = meshio.read(folder / f"integration-points-{i:03}.vtu").point_data
        ids = vtu["integration_point_id"]
        # The first pass already verifies the order, geometry, active mask and stresses.
        offsets = {int(point): k for k, point in enumerate(ids)}
        values = []
        selected = []
        for j, (meta, row) in enumerate(
            zip(data["points"], frame["values"], strict=True)
        ):
            if row is None:
                values.append(None)
                continue
            point = meta[0]
            model = models[row[0]]
            raw = points[point]
            require((model is not None) == (PC in raw), "inconsistent MCC material")
            if model is None:
                values.append(None)
                continue
            selected.append(point)
            keep.add(j)
            values.append(mcc_state(row, model, raw))
        if selected:
            rows = [offsets[point] for point in selected]
            indices(vtu["material_model"][rows], np.zeros(len(rows), int), "MCC model")
            for field in (PC, PLASTIC):
                match(vtu[field][rows], [points[k][field] for k in selected], field)
        frames.append({**frame, "values": values})
    require(keep, "no active Modified Cam Clay points in selection")
    order = sorted(keep)
    for frame in frames:
        frame["values"] = [frame["values"][i] for i in order]
    return {
        **data,
        "schema": MCC_SCHEMA,
        "header": HEADER[: -len(COLUMNS)] + MCC_COLUMNS,
        "points": [data["points"][i] for i in order],
        "frames": frames,
    }


def files(model):
    mcc = model.get("schema") == MCC_SCHEMA
    columns = MCC_COLUMNS if mcc else COLUMNS
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(model["header"] if mcc else HEADER)
    for i, frame in enumerate(model["frames"]):
        for meta, row in zip(model["points"], frame["values"], strict=True):
            writer.writerow(
                [
                    i,
                    *meta,
                    int(row is not None),
                    *(row if row is not None else [None] * len(columns)),
                ]
            )
    template_path = Path(__file__).with_name(
        "stage_mcc.html" if mcc else "stage_stress.html"
    )
    template = template_path.read_text(encoding="utf-8")
    require(template.count("__STRESS__") == 1, "invalid stress template")
    payload = json.dumps(
        model, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    )
    html = template.replace("__STRESS__", payload.replace("<", "\\u003c"))
    return {"index.html": html.encode(), "stress.csv": stream.getvalue().encode()}


def generate(job, output, region=None, *, check=False, mcc=False):
    schema = MCC_SCHEMA if mcc else SCHEMA
    require(__debug__, "enable assertions")
    if check:
        saved = review.read(output / "stress.json")
        require(
            region is None and saved["schema"] == schema,
            "expected saved stress settings",
        )
        region = saved["region"]
    else:
        require(not output.exists(), "use a new output directory")
    proof = review.sha(job / review.MANIFEST)
    review.assemble(job, check=True)
    paths, record, solver, _ = review.verified_inputs(job)
    run = review.read(job / review.RESULT)
    require(run["provenance"]["solver_binary_sha256"] == solver, "unmatched solver")
    mesh = review.read(job / paths["mesh.json"])
    data = extract(run, mesh, job / "results", record[review.RESULT], region)
    if mcc:
        data = mcc_history(data, run, job / "results")
    products = files(data)
    require(
        review.sha(job / review.MANIFEST) == proof
        and review.sha(job / review.RESULT) == data["source"]
        and review.sha(job / paths["mesh.json"]) == record["mesh.json"],
        "source changed during export",
    )
    manifest = {
        "schema": schema,
        "region": region,
        "review_sha256": proof,
        "result_sha256": data["source"],
        "files_sha256": {
            key: hashlib.sha256(blob).hexdigest() for key, blob in products.items()
        },
    }
    if check:
        require(saved == manifest, "stress inventory changed")
        for f, blob in products.items():
            require((output / f).read_bytes() == blob, "changed output: " + f)
    else:
        products["stress.json"] = (
            json.dumps(manifest, sort_keys=True, indent=2) + "\n"
        ).encode()
        output.mkdir(parents=True)
        for name in ("stress.csv", "stress.json", "index.html"):
            with (output / name).open("xb") as stream:
                stream.write(products[name])
    return len(data["points"]), len(data["frames"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--mcc",
        action="store_true",
        help="Modified Cam Clay yield surfaces and plastic history",
    )
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--region", type=int, help="one soil region, default all")
    group.add_argument("--check", action="store_true", help="recheck the saved output")
    a = cli.parse_args()
    try:
        n, m = generate(a.job, a.output, a.region, check=a.check, mcc=a.mcc)
    except (ValueError, KeyError, OSError, TypeError) as exc:
        cli.error(str(exc))
    print(
        f"{'Checked' if a.check else 'Exported'} {n} points, {m} frames: {a.output / 'index.html'}"
    )
