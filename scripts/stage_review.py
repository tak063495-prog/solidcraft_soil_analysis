"""Assemble an offline index from a completed Invoke-Stages job, or recheck its files."""

import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import sys
from html import escape
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
SOLVER = "solver/soil-fem-3d.exe"
RESULT = "stage-results.json"
DIAGNOSTICS = "stage-diagnostics.html"
SECTION = "stage-section.html"
JOINT = "joint-review.html"
INDEX = "index.html"
TABLE = "stage-summary.csv"
MANIFEST = "stage-review.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def payload(path):
    html = path.read_text(encoding="utf8")
    begin = html.index("<script ")
    tag, body = html[begin:].split(">", 1)
    require('type="application/json"' in tag, "missing review data")
    return json.loads(body.split("</script>", 1)[0])


def verified_inputs(job):
    accepted = read(job / "accepted-stage-run.json")
    require(
        accepted["schema"] == "soil-fem-accepted-staged-run/1", "accepted run required"
    )
    inventory = accepted["inputs_and_results_sha256"]
    # Do not follow the absolute source paths in a copied package.
    records = {p.replace("\\", "/").rsplit("/", 1)[-1]: h for p, h in inventory.items()}
    require(
        len(inventory) == 4
        and records.keys() == {"mesh.json", "ground.json", "stages.json", RESULT},
        "unexpected accepted inventory",
    )
    paths = {}
    for key, digest in records.items():
        names = [key] if key in ("stages.json", RESULT) else [key, "ground/" + key]
        present = [name for name in names if (job / name).is_file()]
        require(len(present) == 1, "missing or ambiguous input: " + key)
        paths[key] = present[0]
        require(sha(job / present[0]) == digest, "changed input or result: " + key)
    require(sha(job / SOLVER) == accepted["solver_binary_sha256"], "solver changed")
    exported = read(job / "results/export-verification.json")
    require(
        exported["schema"] in ("soil-fem-stage-export/1", "soil-fem-stage-export/2")
        and exported["result_sha256"] == records[RESULT]
        and exported["mesh_sha256"] == records["mesh.json"]
        and (
            exported["schema"] == "soil-fem-stage-export/1"
            or exported.get("integration_point_roundtrip") == "passed"
        )
        and exported["vtu_roundtrip"] == "passed",
        "VTU verification mismatch",
    )
    return paths, records, accepted["solver_binary_sha256"], exported


def check_collections(directory, rows, exported, joint):
    require(exported["frame_count"] == len(rows), "VTU frame count")
    prefixes = {"stages": "stage"}
    if exported["schema"] == "soil-fem-stage-export/2":
        prefixes["integration-points"] = "integration-points"
    if joint:
        require(exported["joint_point_roundtrip"] == "passed", "JOINT verification")
        prefixes["joints"] = "joints"
    for name, prefix in prefixes.items():
        datasets = ElementTree.parse(directory / (name + ".pvd")).findall(
            "./Collection/DataSet"
        )
        for i, (dataset, (stage, _)) in enumerate(zip(datasets, rows, strict=True)):
            expected = f"{prefix}-{i:03}.vtu"
            require(
                dataset.get("file") == expected
                and dataset.get("group") == stage
                and dataset.get("timestep") == str(i)
                and (directory / expected).is_file(),
                "invalid collection entry: " + expected,
            )


def joint_values(points, values):
    weights = {"open": 0.0, "stick": 0.0, "slip": 0.0}
    pressure = 0.0
    for p, v in zip(points, values, strict=True):
        if v["status"] in ("tied", "inactive"):
            continue
        w = p["weight"]
        require(
            math.isfinite(w)
            and w > 0
            and math.isfinite(v["pressure"])
            and v["pressure"] >= 0,
            "invalid contact data",
        )
        weights[v["status"]] += w
        pressure += w * v["pressure"]
    area = math.fsum(weights.values())
    return {
        "active_joint_m2": area,
        "opening_percent": 100 * weights["open"] / area if area else None,
        "sliding_percent": 100 * weights["slip"] / area if area else None,
        "effective_contact_kpa": pressure / area if area else None,
    }


def frame_summary(section, mechanics, contact):
    require(
        mechanics["schema"]
        in (
            "soil-fem-stage-verification/1",
            "soil-fem-stage-verification/2",
            "soil-fem-wet-joint-independent-verification/1",
        ),
        "unsupported mechanical audit",
    )
    wet = mechanics["schema"] == "soil-fem-wet-joint-independent-verification/1"
    require(
        (mechanics.get("passed") is True and contact is not None and contact["wet"])
        if wet
        else mechanics.get("vtu_roundtrip") == "passed",
        "unsuccessful mechanical audit",
    )
    steps = section["frames"]
    require(
        steps and (contact is None or len(contact["frames"]) == len(steps)),
        "contact frame count",
    )
    rows = []
    for i, (frame, check) in enumerate(zip(steps, mechanics["frames"], strict=True)):
        require(frame["name"] == check["name" if wet else "stage"], "unmatched stage")
        residual = check[
            "relative_force_residual" if wet else "independent_force_residual"
        ]
        require(math.isfinite(residual) and residual >= 0, "invalid residual")
        nodes = frame["total"]
        require(
            type(frame["active"]) is int and frame["active"] > 0,
            "invalid element count",
        )
        require(
            len(nodes) == len(section["xyz"])
            and all(v is None or len(v) == 3 for v in nodes),
            "nodal count or shape",
        )
        values = [
            (index, math.hypot(*v)) for index, v in enumerate(nodes) if v is not None
        ]
        require(
            values and all(math.isfinite(a) for _, a in values), "invalid nodal field"
        )
        node, peak = max(values, key=lambda item: item[1])
        sag = min((v[2], j) for j, v in enumerate(nodes) if v is not None)
        row = {
            "frame_index": i,
            "active_elements": frame["active"],
            "active_nodes": len(values),
            "max_total_norm_mm": peak,
            "max_total_norm_node": node,
            "min_total_z_mm": sag[0],
            "min_total_z_node": sag[1],
            "independent_relative_force_residual": residual,
        }
        if contact:
            source = contact["frames"][i]
            require(source["name"] == frame["name"], "contact stage")
            row.update(joint_values(contact["points"], source["values"]))
        rows.append((frame["name"], row))
    return rows


def csv_bytes(rows):
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=list(rows[0][1]))
    writer.writeheader()
    # Numerical columns only, even for an arbitrary user-supplied stage name.
    for _, row in rows:
        writer.writerow(row)
    return text.getvalue().encode("utf8")


def table(rows, joints):
    def fmt(x):
        return "—" if x is None else f"{x:.6g}"

    heads = [
        "工程",
        "有効要素",
        "全変位量の最大<br>mm",
        "Zの最小<br>mm",
        "独立力残差比",
    ]
    if joints:
        heads.extend(["有効面積<br>m²", "開離<br>%", "滑り<br>%", "平均有効圧<br>kPa"])
    top = max(row["max_total_norm_mm"] for _, row in rows)
    body = []
    for name, row in rows:
        width = 100 * row["max_total_norm_mm"] / top if top else 0
        stage = f"<span>{row['frame_index']:02d}</span> {escape(name)}"
        node = f"<small>節点 {row['max_total_norm_node']}</small>"
        bar = f'<i style="width:{width:.3f}%"></i>'
        low = f"<small>節点 {row['min_total_z_node']}</small>"
        cells = [
            stage,
            str(row["active_elements"]),
            fmt(row["max_total_norm_mm"]) + node + bar,
            fmt(row["min_total_z_mm"]) + low,
            fmt(row["independent_relative_force_residual"]),
        ]
        if joints:
            cells.extend(
                fmt(row[key])
                for key in (
                    "active_joint_m2",
                    "opening_percent",
                    "sliding_percent",
                    "effective_contact_kpa",
                )
            )
        body.append("<tr>" + "".join(f"<td>{v}</td>" for v in cells) + "</tr>")
    return (
        "<thead><tr>"
        + "".join(f"<th scope='col'>{h}</th>" for h in heads)
        + "</tr></thead><tbody>"
        + "".join(body)
        + "</tbody>"
    )


def index(rows, digest, diagnostics, joint, paths, bodies=""):
    def link(name, text):
        return f'<a href="{name}">{text}</a>'

    links = [
        (SECTION, "断面図", "断面で変位・有効応力を読み、点の履歴を CSV 保存"),
        (DIAGNOSTICS, "試行の診断", "工程別の残差、試行幅、棄却の理由を確認"),
    ]
    extra = ""
    if joint:
        links.insert(1, (JOINT, "接触面", "各積分点の圧力と摩擦滑りの履歴を確認"))
        extra = "開離と滑りは有効な接触面に対する積分点の面積率です。平均有効圧は水圧を除き、開離点を含む有効面積で平均します。結合拘束と無効点は除外し、有効面積ゼロのときは「—」で表示します。"
    resources = [
        (TABLE, "工程別の数値 CSV"),
        ("stage-verification.json", "力の検査記録"),
        ("results/export-verification.json", "VTU の照合"),
        ("results/stages.pvd", "地盤の PVD"),
        (paths["mesh.json"], "メッシュ"),
        (paths["ground.json"], "地盤条件"),
        ("stages.json", "工程条件"),
        (RESULT, "求解結果"),
    ]
    controls = "".join(
        f'<a href="{h}"><strong>{t}　↗</strong><div>{note}</div></a>'
        for h, t, note in links
    )
    summary = [
        ("工程（初期状態を含む）", len(rows)),
        ("受理", diagnostics["accepted"]),
        ("棄却", diagnostics["rejected"]),
        ("うち検証用棄却", diagnostics["verification"]),
    ]
    template = Path(__file__).with_name("stage_review.html").read_text(encoding="utf8")
    return template.format(
        cards=controls,
        summary="".join(f"<div><b>{v:,}</b>{k}</div>" for k, v in summary),
        data=table(rows, joint),
        extra=extra,
        bodies=bodies,
        links="".join(link(k, v) for k, v in resources),
        digest=digest,
    ).encode("utf8")


def assemble(job, *, check=False, solver=None):
    if not check:
        for f in (INDEX, TABLE, MANIFEST):
            require(not (job / f).exists(), "already exists: " + f)
    paths, records, producer, exported = verified_inputs(job)
    digest = records[RESULT]
    diagnostics = payload(job / DIAGNOSTICS)
    section = payload(job / SECTION)
    require(
        diagnostics["sha256"] == digest == section["source"]
        and diagnostics["status"] == "complete"
        and section["solver"] == producer
        and diagnostics["frameCount"] == len(section["frames"]),
        "unmatched stage outputs",
    )
    contact = None
    if diagnostics["resultSchema"] in (
        "soil-fem-stage-result/9",
        "soil-fem-stage-result/13",
        "soil-fem-stage-result/15",
    ):
        if not check:
            require(
                solver is not None and sha(solver) == producer,
                "explicit matching solver required",
            )
            require(not (job / JOINT).exists(), "already exists: " + JOINT)
            subprocess.run(
                [
                    sys.executable,
                    "-X",
                    "utf8",
                    ROOT / "tools/export_joint_review.py",
                    job / RESULT,
                    job / JOINT,
                    "--mesh",
                    job / paths["mesh.json"],
                    "--solver",
                    solver.resolve(),
                ],
                check=True,
            )
        contact = payload(job / JOINT)
        require(
            contact["meshHash"] == section["mesh"]
            and contact["sha256"] == digest
            and contact["schema"] == diagnostics["resultSchema"],
            "unmatched JOINT output",
        )
    mechanics = read(job / "stage-verification.json")
    # Standard K0 tetra4 uses the original cell-only VTU writer. Do not
    # accept its shorter inventory for high-order or contact packages.
    legacy = exported["schema"] == "soil-fem-stage-export/1"
    require(
        legacy == (mechanics["schema"] == "soil-fem-stage-verification/1")
        and (
            not legacy
            or (
                diagnostics["resultSchema"] == "soil-fem-stage-result/1"
                and all(len(cell) == 4 for cell in section["cells"])
            )
        ),
        "incompatible export and verification schemas",
    )
    rows = frame_summary(section, mechanics, contact)
    body_html = ""
    cad = {}
    outputs = {TABLE: csv_bytes(rows)}
    schema = "soil-fem-stage-review/1"
    # V1 indexes predate body reports. Rechecking them must not add files.
    with_cad = (job / "ground/bodies.json").is_file()
    if check:
        with_cad = read(job / MANIFEST)["schema"] == "soil-fem-stage-review/2"
    if with_cad:
        if __package__:
            from . import stage_bodies
        else:
            import stage_bodies

        schema = "soil-fem-stage-review/2"
        require(paths["mesh.json"] == "ground/mesh.json", "misplaced CAD package")
        mesh, sources = stage_bodies.load_sources(job / "ground")
        cad = {"ground/" + k: v for k, v in sources.items()}
        body_rows = stage_bodies.summarize(mesh, section)
        body_html = stage_bodies.render(body_rows, [name for name, _ in rows])
        outputs[stage_bodies.TABLE] = csv_bytes(body_rows)
    outputs[INDEX] = index(
        rows, digest, diagnostics, contact is not None, paths, body_html
    )
    files = [
        *paths.values(),
        SOLVER,
        DIAGNOSTICS,
        SECTION,
        "stage-verification.json",
        "accepted-stage-run.json",
    ]
    if contact is not None:
        files.append(JOINT)
    if (job / "job-source.json").exists():
        receipt = read(job / "job-source.json")
        imported = receipt["files_sha256"]
        require(
            receipt["schema"] == "soil-fem-stages-job-import/1"
            and receipt["result_sha256"] == digest
            and imported["inputs/mesh.json"] == records["mesh.json"]
            and imported["inputs/ground.json"] == records["ground.json"]
            and imported["inputs/case.json"] == records["stages.json"]
            and imported[SOLVER] == producer,
            "job source differs from review",
        )
        files.append("job-source.json")
    check_collections(job / "results", rows, exported, contact is not None)
    files.extend(
        p.relative_to(job).as_posix()
        for p in sorted((job / "results").iterdir())
        if p.is_file()
    )
    hashes = {key: sha(job / key) for key in files}
    require(
        all(sha(job / key) == expected for key, expected in cad.items()),
        "CAD files changed during review",
    )
    hashes.update(cad)
    require(
        hashes[SOLVER] == producer
        and all(hashes[path] == records[key] for key, path in paths.items()),
        "job changed",
    )
    hashes.update({k: hashlib.sha256(v).hexdigest() for k, v in outputs.items()})
    inventory = {"schema": schema, "files_sha256": hashes}
    if check:
        require(read(job / MANIFEST) == inventory, "review file inventory changed")
        for filename, content in outputs.items():
            require(
                (job / filename).read_bytes() == content, "review changed: " + filename
            )
    else:
        outputs[MANIFEST] = (
            json.dumps(inventory, indent=2, sort_keys=True) + "\n"
        ).encode()
        # Publish the index last, after every data file and the manifest.
        for filename in sorted(outputs, key=lambda f: (f == INDEX, f == MANIFEST)):
            with (job / filename).open("xb") as stream:
                stream.write(outputs[filename])
    return len(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--check",
        action="store_true",
        help="check files only, without running the solver",
    )
    mode.add_argument(
        "--solver", type=Path, help="trusted solver for JOINT mesh identity"
    )
    args = parser.parse_args()
    count = assemble(args.job.resolve(), check=args.check, solver=args.solver)
    print(("Checked" if args.check else "Indexed"), count, "frames")
