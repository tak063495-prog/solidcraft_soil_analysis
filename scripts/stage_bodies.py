"""Summarize active reference volumes on the verified, straight-sided stage mesh."""

import hashlib
import json
import math
from html import escape

TABLE = "stage-bodies.csv"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_sources(folder):
    """Follow only local files produced by the CAD importer and JOINT splitter."""

    def read(name):
        return json.loads((folder / name).read_bytes())

    meta = read("mesh.provenance.json")
    bodies = read("bodies.json")
    mesh = read("mesh.json")
    expected = {"bodies.json": meta["cad_manifest_sha256"]}
    require(
        bodies["schema"] == "soil-fem-cad-bodies/1"
        and mesh["units"] == bodies["units"] == "m-kN-kPa"
        and meta["ground_sha256"] == bodies["ground_sha256"],
        "unmatched CAD metadata",
    )
    prepared = folder / "model-input-package.json"
    if prepared.exists():
        model = read(prepared.name)
        require(
            model["schema"] == "soil-fem-prepared-model-import/1"
            and model["physics_replaced_explicitly"] is True,
            "invalid prepared import",
        )
        expected["prepared-ground.json"] = bodies["ground_sha256"]
        expected["ground.json"] = model["ground_sha256"]
        expected[prepared.name] = sha(prepared)
    else:
        expected["ground.json"] = bodies["ground_sha256"]

    if "joint_split" in meta:
        split = meta["joint_split"]
        expected["joint-split-spec.json"] = split["spec_sha256"]
        expected["mesh-conformal.json"] = split["source_mesh_sha256"]

    records = bodies["regions"] + bodies.get("excavation_tools", [])
    ids = [item["id"] for item in records]
    require(
        all(type(i) is int and i > 0 for i in ids) and len(set(ids)) == len(ids),
        "invalid CAD body numbers",
    )
    for record in records:
        name = f"body-{record['id']:04}.step"
        require(record["step"] == name, "unexpected STEP filename")
        expected[name] = record["source_sha256"]
    expected["mesh.provenance.json"] = sha(folder / "mesh.provenance.json")
    for name, digest in expected.items():
        path = folder / name
        require(
            not path.is_symlink() and sha(path) == digest, "changed CAD input: " + name
        )
    source = {r["id"]: r for r in bodies["regions"]}
    require(
        len(mesh["regions"]) == len(source)
        and {r["id"] for r in mesh["regions"]} == source.keys(),
        "missing CAD region",
    )
    for r in mesh["regions"]:
        require(
            all(
                source[r["id"]][k] == r[k]
                for k in ("body", "material_id", "volume_m3", "source_sha256")
            ),
            "mesh region does not match CAD source",
        )
    return mesh, expected


def volume(nodes, cell):
    # Mid-edge nodes have already been checked by export_stage_section.
    a, b, c, d = (nodes[i] for i in cell[:4])
    x, y, z = (b[j] - a[j] for j in range(3))
    u, v, w = (c[j] - a[j] for j in range(3))
    p, q, r = (d[j] - a[j] for j in range(3))
    value = (x * (v * r - w * q) - y * (u * r - w * p) + z * (u * q - v * p)) / 6
    require(math.isfinite(value) and value > 0, "invalid tetrahedron")
    return value


def summarize(mesh, section):
    nodes = mesh["nodes"]
    cells = mesh.get("tetrahedra10") or mesh["tetrahedra"]
    require(
        nodes == section["xyz"] and cells == section["cells"],
        "section differs from source mesh",
    )
    regions = {r["id"]: r for r in mesh["regions"]}
    members = {key: [] for key in regions}
    volumes = []
    for i, (cell, region) in enumerate(zip(cells, mesh["region_ids"], strict=True)):
        require(region in members, "missing region")
        members[region].append(i)
        volumes.append(volume(nodes, cell))
    require(all(members.values()), "empty CAD region")
    rows = []
    previous = None
    for index, frame in enumerate(section["frames"]):
        fields = frame["cells"]
        require(
            len(fields) == len(cells)
            and sum(item is not None for item in fields) == frame["active"],
            "bad active cells",
        )
        for key, indices in members.items():
            body = regions[key]
            cad = body["volume_m3"]
            require(math.isfinite(cad) and cad > 0, "invalid STEP volume")
            active = [i for i in indices if fields[i] is not None]
            require(
                all(
                    fields[i][1] == key and math.isfinite(fields[i][3]) for i in active
                ),
                "inconsistent cell field",
            )
            current = math.fsum(volumes[i] for i in active)
            stress = math.fsum(volumes[i] * fields[i][3] for i in active)
            removed = added = 0.0
            if previous is not None:
                removed = math.fsum(
                    volumes[i]
                    for i in indices
                    if previous[i] is not None and fields[i] is None
                )
                added = math.fsum(volumes[i] for i in active if previous[i] is None)
            rows.append(
                (
                    body["body"],
                    {
                        "frame_index": index,
                        "region_id": key,
                        "cad_volume_m3": cad,
                        "mesh_volume_m3": math.fsum(volumes[i] for i in indices),
                        "active_cells": len(active),
                        "active_volume_m3": current,
                        "deactivated_volume_m3": removed,
                        "activated_volume_m3": added,
                        "mean_effective_zz_kpa": stress / current if current else None,
                    },
                )
            )
        previous = fields
    return rows


def render(rows, stage_names, *, links=True):
    headers = [
        "工程",
        "ボディ",
        "STEP<br>m³",
        "全要素<br>m³",
        "有効<br>m³",
        "無効化<br>m³",
        "有効化<br>m³",
        "平均鉛直有効応力<br>kPa",
    ]
    data = []
    for name, row in rows:
        index = row["frame_index"]
        values = [
            f"<span>{index:02d}</span> {escape(stage_names[index])}",
            f"{row['region_id']}　{escape(name)}",
        ]
        for key in (
            "cad_volume_m3",
            "mesh_volume_m3",
            "active_volume_m3",
            "deactivated_volume_m3",
            "activated_volume_m3",
            "mean_effective_zz_kpa",
        ):
            value = row[key]
            values.append("—" if value is None else f"{value:.6g}")
        data.append("<tr>" + "".join(f"<td>{v}</td>" for v in values) + "</tr>")
    columns = "".join(f'<th scope="col">{label}</th>' for label in headers)
    summary = f"""<h2 id="bodies">ボディごとの体積と応力</h2>
<div class="sheet" tabindex="0" role="region" aria-labelledby="bodies"><table>
<thead><tr>{columns}</tr></thead><tbody>{"".join(data)}</tbody></table></div>
<p>STEP は元形状の体積、全要素と有効は変形前のメッシュの体積です。無効化・有効化は直前の工程末から状態が変わった要素を集計します。工程内で元に戻った変化は含みません。鉛直有効応力は圧縮を正とし、有効要素の体積で加重平均しています。</p>
"""
    if not links:
        return summary
    return (
        summary
        + f"""<p><a href="{TABLE}">ボディ別の数値 CSV</a>　<a href="ground/bodies.json">CAD ボディと STEP の記録</a></p>
"""
    )
