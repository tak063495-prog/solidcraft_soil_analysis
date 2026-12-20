"""Assemble the offline Windows trial from five verified public example jobs."""

import argparse
import base64
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

if __package__:
    from . import (
        stage_report,
        trial_attempts,
        trial_contact,
        trial_elastic,
        trial_events,
        trial_joint,
        trial_plastic,
        trial_pressure,
        trial_release,
        trial_retries,
        trial_seam,
        trial_sheet,
        trial_slope,
        trial_strain,
        trial_validation,
        trial_volume,
    )
else:
    import stage_report
    import trial_attempts
    import trial_contact
    import trial_elastic
    import trial_events
    import trial_joint
    import trial_plastic
    import trial_pressure
    import trial_release
    import trial_retries
    import trial_seam
    import trial_sheet
    import trial_slope
    import trial_strain
    import trial_validation
    import trial_volume

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parent / "examples"
SOLVER = "soil-fem-3d.exe"
LAUNCHER = "SolidCraft.exe"
SLOPE = HERE.parent / "interim" / "2026-12-13-slope-linear"
SLOPE_REPORTS = trial_slope.REPORTS
MATERIAL = HERE.parent / "interim/2026-12-13-nc-entry/terminal-comparison.html"
MATERIAL_SHA = "140bf08f4a832b11dc520cbf7e9fca3b295b8e598a53c9e13ff771cdcbf09915"
TANGENT = MATERIAL.with_name("terminal-tangents.html")
TANGENT_SHA = "6a54cad873834173c530e7c9086afa6690f26e431dc55ac5cf0879558afedfa7"
INPUTS = ("ground/mesh.json", "ground/ground.json", "stages.json")
COLUMN = "stages-geostatic-column"
CONTACT = ("joint-water-column-tet10-mesh", "ground-joint-water-mc")
SAMPLES = {
    "Column": (
        "載荷と除荷",
        "モール・クーロン",
        "小さな荷重を加えてから取り除きます。初期状態と除荷後の最大変位を比べてみましょう。",
        ("mc-column-mesh", "ground-geostatic-mc-column", COLUMN),
    ),
    "MccColumn": (
        "粘土の圧密履歴",
        "修正 Cam Clay",
        "「修正 Cam Clay」で積分点を選び、載荷と除荷に伴う応力経路と降伏面を確認できます。",
        (
            "seepage-column-tet4-mesh",
            "ground-geostatic-mcc-column",
            "stages-geostatic-mcc-refined",
        ),
    ),
    "WetCycle": (
        "開離と再接触",
        "湿潤接触面",
        "「接触面」で開離と再接触を切り替えると、地盤が離れてから再び接触圧が生じる様子を追えます。",
        (*CONTACT, "stages-joint-water-cycle"),
    ),
    "WetRefined": (
        "接触の刻みを細分化",
        "湿潤接触面",
        "同じ載荷経路を細かい刻みで計算します。例 03 と再接触時の変位や「試行履歴」の棄却数を比べてみましょう。",
        (*CONTACT, "stages-joint-water-refined"),
    ),
    "SeepageReset": (
        "浸透流から静水圧へ",
        "水圧条件の切り替え",
        "「応力経路」で浸透流を与えた工程と静水圧に戻した工程を選び、有効応力と全応力を比べてみましょう。",
        (*CONTACT, "stages-joint-water-reset"),
    ),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fingerprint(data):
    # Same normalization as TrialLauncher. Keep all other bytes, including provenance,
    # rejected attempts, residuals, and the entire solution at each frame.
    return sha(
        re.sub(rb'(?m)^( +"elapsed_seconds": )[0-9eE.+-]+(?=,?\r?$)', rb"\g<1>0", data)
    )


def trial_reader(report, column=None, tick=4):
    """Keep the audited data intact, identify the load and support stage links."""
    marker = b"</body></html>"
    if report.count(marker) != 1:
        raise ValueError("unexpected report structure")
    if column is not None:
        if (
            column not in trial_pressure.COLUMNS
            or type(tick) is not int
            or tick not in trial_pressure.TICKS
        ):
            raise ValueError("unknown pressure report")
        label = f"{column} · {tick / 4:.2f} kPa".encode()
        for tag in (b"title", b"h1"):
            begin = b"<" + tag + b">"
            end = b"</" + tag + b">"
            if (
                report.count(begin) != 1
                or report.count(end) != 1
                or report.find(begin) > report.find(end)
            ):
                raise ValueError("unexpected pressure report heading")
            prefix, rest = report.split(begin)
            report = prefix + begin + label + end + rest.split(end, 1)[1]
    link = rb"""<script>
(() => {
  const step = new URLSearchParams(location.search).get("step");
  const field = document.getElementById("step");
  if (step !== null && /^[0-9]+$/.test(step) && Number(step) < field.options.length) {
    field.selectedIndex = Number(step);
    field.dispatchEvent(new Event("change"));
  }
})();
</script>
"""
    return report.replace(marker, link + marker)


def pressure_report(work, solver, src, tick):
    """Use the same checked result as the plotted point, without another solve."""
    from export_stage_diagnostics import export as diagnostics
    from export_stage_section import export as section

    if __package__:
        from . import stage_review, stage_stress
    else:
        import stage_review
        import stage_stress

    for name in ("mesh.json", "ground.json"):
        shutil.copyfile(src / name, work / name)
    (work / "solver").mkdir()
    shutil.copyfile(solver, work / stage_review.SOLVER)
    result = work / stage_review.RESULT
    diagnostics(result, work / stage_review.DIAGNOSTICS)
    section(work / "mesh.json", result, work / stage_review.SECTION, solver)
    stage_review.assemble(work, solver=solver)
    mcc = src.name == "MccColumn"
    stage_stress.generate(work, work / ("mcc" if mcc else "stress"), mcc=mcc)
    model = stage_report.collect(work)
    if model["result"] != sha(result.read_bytes()) or len(model["frames"]) != 3:
        raise ValueError("unmatched pressure report")
    return trial_reader(stage_report.render(model), src.name, tick)


def nodal_fields(data, frames, mesh):
    """Bind the archived displacement vectors to the displayed stages and mesh."""
    count = len(mesh["nodes"])
    if (
        not count
        or not frames
        or not data.get("frames")
        or data.get("complete") is not True
        or data["reference_displacement_m"]
        != data["frames"][0]["state"]["displacement_m"]
    ):
        raise ValueError("invalid displacement reference")
    fields = []
    for i, (f, row) in enumerate(zip(data["frames"], frames, strict=True)):
        u = f["state"]["displacement_m"]
        if (
            f["name"] != row["name"]
            or row["frame_index"] != i
            or len(u) != count
            or count != row["active_nodes"]
            or any(
                len(v) != 3
                or any(type(x) not in (float, int) or not math.isfinite(x) for x in v)
                for v in u
            )
        ):
            raise ValueError("invalid nodal field")
        norms = [1000 * math.hypot(*v) for v in u]
        vertical = [1000 * v[2] for v in u]
        for name, values, extreme in (
            ("max_total_norm", norms, max),
            ("min_total_z", vertical, min),
        ):
            k = row[name + "_node"]
            value = row[name + "_mm"]
            if (
                type(k) is not int
                or not 0 <= k < count
                or not all(
                    math.isclose(x, value, rel_tol=1e-13, abs_tol=1e-14)
                    for x in (extreme(values), values[k])
                )
            ):
                raise ValueError("nodal extremum disagrees with stage summary")
        fields.append(u)
    return fields


def collect(job, spec, solver_hash, dest):
    label, kind, hint, expected = spec
    model = stage_report.collect(job)
    report = stage_report.render(model)
    if (job / "report.html").read_bytes() != report or model["solver"] != solver_hash:
        raise ValueError(f"{job.name}: report or solver mismatch")
    extra = "修正 Cam Clay" if job.name == "MccColumn" else "応力経路"
    if not any(page["label"] == extra for page in model["pages"]):
        raise ValueError(f"{job.name}: missing {extra}")
    result = (job / "stage-results.json").read_bytes()
    if sha(result) != model["result"] or json.loads(result)["complete"] is not True:
        raise ValueError(f"{job.name}: incomplete or changed result")
    dest.mkdir()
    for source, example in zip(INPUTS, expected, strict=True):
        data = (job / source).read_bytes()
        if data != (EXAMPLES / (example + ".json")).read_bytes():
            raise ValueError(f"{job.name}: unexpected input {source}")
        (dest / Path(source).name).write_bytes(data)
    column = job.name if job.name in trial_pressure.COLUMNS else None
    (dest / "report.html").write_bytes(trial_reader(report, column))
    (dest / "stage-summary.csv").write_bytes(model["csv"]["stage-summary.csv"].encode())
    return {
        "id": job.name,
        "title": label,
        "kind": kind,
        "hint": hint,
        "frames": model["frames"],
        "displacements_m": nodal_fields(
            json.loads(result),
            model["frames"],
            json.loads((dest / "mesh.json").read_bytes()),
        ),
        # file: links to JSON may navigate away from the trial instead of downloading.
        "downloads": {
            name: base64.b64encode((dest / name).read_bytes()).decode("ascii")
            for name in ("mesh.json", "ground.json", "stages.json", "stage-summary.csv")
        },
        "accepted": model["attempts"]["accepted"],
        "rejected": model["attempts"]["rejected"],
        "fingerprint": fingerprint(result),
    }


CONTACT_METRICS = (
    ("max_total_norm_mm", "最大節点変位量", "mm"),
    ("min_total_z_mm", "最小鉛直変位", "mm"),
    ("effective_contact_kpa", "有効接触圧", "kPa"),
    ("opening_percent", "開離面積率", "%"),
    ("sliding_percent", "滑り面積率", "%"),
)


def all_stages_csv(samples):
    """Join the five checked stage tables in tour order, keeping original decimals."""
    if [s["id"] for s in samples] != list(SAMPLES):
        raise ValueError("wrong sample order")
    data = io.StringIO(newline="")
    writer = csv.writer(data)
    common = (
        "frame_index",
        "active_elements",
        "active_nodes",
        "max_total_norm_mm",
        "max_total_norm_node",
        "min_total_z_mm",
        "min_total_z_node",
        "independent_relative_force_residual",
    )
    joint = (
        "active_joint_m2",
        "opening_percent",
        "sliding_percent",
        "effective_contact_kpa",
    )
    writer.writerow(("position", "sample", "sample_title", "stage", *common, *joint))
    pos = 0
    for sample, count in zip(samples, (3, 3, 7, 7, 9), strict=True):
        name = sample["id"]
        raw = base64.b64decode(sample["downloads"]["stage-summary.csv"], validate=True)
        rows = csv.DictReader(io.StringIO(raw.decode("utf8"), newline=""))
        keys = common if count == 3 else common + joint
        deck = json.loads(
            base64.b64decode(sample["downloads"]["stages.json"], validate=True)
        )
        stages = ["initial_equilibrated", *[s["name"] for s in deck["stages"]]]
        if (
            rows.fieldnames != list(keys)
            or len(sample["frames"]) != count
            or len(stages) != count
        ):
            raise ValueError("different stage layout")
        for i, (frame, row) in enumerate(zip(sample["frames"], rows, strict=True)):
            if (
                frame["frame_index"] != i
                or row["frame_index"] != str(i)
                or set(row) != set(keys)
                or frame["name"] != stages[i]
                or not re.fullmatch("[a-z][a-z_]*", frame["name"])
            ):
                raise ValueError("different stage order or name")
            for key in keys:
                value = frame.get(key)
                if row[key] is None or not (
                    (value is None and row[key] == "" and key in joint)
                    or (
                        isinstance(value, (float, int))
                        and math.isfinite(value)
                        and float(row[key]) == value
                    )
                ):
                    raise ValueError("different stage value: " + key)
            pos += 1
            writer.writerow(
                (
                    pos,
                    name,
                    SAMPLES[name][0],
                    frame["name"],
                    *(row.get(k, "") for k in common + joint),
                )
            )
    return data.getvalue().encode("utf-8-sig")


def contact_pair(samples):
    """Match the two contact histories by load path, never by displacement."""
    by_id = {s["id"]: s for s in samples}
    a, b = (by_id[k] for k in ("WetCycle", "WetRefined"))
    for filename in ("mesh.json", "ground.json"):
        if a["downloads"][filename] != b["downloads"][filename]:
            raise ValueError("contact geometry or ground differs")

    def path(s):
        case = json.loads(base64.b64decode(s["downloads"]["stages.json"]))
        for stage in case["stages"]:
            stage.pop("initial_increment", None)
        return case["boundary"], case["stages"], case["verification_reject_once_stages"]

    boundary, stages, forced = path(a)
    other_boundary, other_stages, other_forced = path(b)
    if (
        (boundary, stages) != (other_boundary, other_stages)
        or forced != ["shear", "open", "reverse"]
        or other_forced
    ):
        raise ValueError("contact loading or forced rejection schedule changed")
    names = ["initial_equilibrated", *(stage["name"] for stage in stages)]
    if len(names) != 7 or len(set(names)) != len(names):
        raise ValueError("expected seven distinct contact stages")
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(
        (
            "frame_index",
            "stage",
            "metric",
            "unit",
            "WetCycle",
            "WetRefined",
            "refined_minus_cycle",
            "difference_unit",
        )
    )
    for i, (name, left, right) in enumerate(
        zip(names, a["frames"], b["frames"], strict=True)
    ):
        if any((f["frame_index"], f["name"]) != (i, name) for f in (left, right)):
            raise ValueError("contact frame order mismatch")
        for key, _, unit in CONTACT_METRICS:
            x, y = left[key], right[key]
            if not all(type(v) in (int, float) and math.isfinite(v) for v in (x, y)):
                raise ValueError("contact comparison needs finite values")
            writer.writerow(
                (i, name, key, unit, x, y, y - x, "pp" if unit == "%" else unit)
            )
    return {
        "metrics": CONTACT_METRICS,
        "csv": base64.b64encode(stream.getvalue().encode()).decode("ascii"),
    }


def build_launcher(root, samples, compiler, pressure):
    files = sorted(p for p in root.rglob("*") if p.is_file())
    catalog = [
        "\t".join(("sample", s["id"], s["title"], s["fingerprint"])) for s in samples
    ]
    for sample, rows in pressure.items():
        for row in rows:
            catalog.append(
                "\t".join(
                    (
                        "pressure",
                        sample,
                        f"{row['pressure_kpa']:.2f}",
                        row["fingerprint"],
                        row["deck"],
                        f"{row['loaded_mm']:.5f}",
                        f"{row['remaining_mm']:.5f}",
                        row["report"],
                    )
                )
            )
    catalog.extend(
        "\t".join(("file", p.relative_to(root).as_posix(), sha(p.read_bytes())))
        for p in files
    )
    resource = root.parent / "trial.tsv"
    resource.write_bytes(("\n".join(catalog) + "\n").encode())
    subprocess.run(
        [
            compiler,
            "/nologo",
            "/target:winexe",
            "/platform:x64",
            "/optimize+",
            "/codepage:65001",
            "/r:System.Windows.Forms.dll",
            "/r:System.Drawing.dll",
            "/r:System.Runtime.Serialization.dll",
            "/resource:trial.tsv,trial.tsv",
            "/resource:" + str(HERE / "project_report.html") + ",project.html",
            "/out:" + str(root / LAUNCHER),
            HERE / "TrialLauncher.cs",
            HERE / "StageProject.cs",
        ],
        check=True,
        cwd=root.parent,
    )
    subprocess.run([root / LAUNCHER, "--check"], check=True)


def material_page(source=MATERIAL):
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    if sha(raw) != MATERIAL_SHA:
        raise ValueError("changed NC-01 comparison")
    return raw


def tangent_page(source=TANGENT):
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    if sha(raw) != TANGENT_SHA:
        raise ValueError("changed NC-01 tangent page")
    return raw


def pack(jobs, solver, out, compiler):
    archive = out.with_suffix(".zip")
    if out.suffix or out.exists() or archive.exists():
        raise ValueError(
            "use a new output directory name without extension and a free .zip path"
        )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp) / out.name
        (root / "bin").mkdir(parents=True)
        shutil.copyfile(solver, root / "bin" / SOLVER)
        digest = sha((root / "bin" / SOLVER).read_bytes())
        samples = [
            collect(jobs / key, spec, digest, root / key)
            for key, spec in SAMPLES.items()
        ]
        pressure = trial_pressure.generate(
            root, root / "bin" / SOLVER, samples, fingerprint, pressure_report
        )
        records = trial_attempts.catalog(samples, jobs, fingerprint)
        attempts = trial_attempts.render(records)
        (root / "events.html").write_bytes(trial_events.render(records, root))
        (root / "retries.html").write_bytes(trial_retries.render(records))
        (root / "attempts.html").write_bytes(attempts)
        template = (HERE / "trial_home.html").read_text(encoding="utf-8")
        if any(
            template.count(key) != 1
            for key in (
                "__SAMPLES__",
                "__ATTEMPTS_HASH__",
                "__CONTACT__",
                "__STAGE_TABLE__",
                "__INPUT_VIEW__",
                "__MOVEMENT_VIEW__",
                "__GUIDE_VIEW__",
                "__RESULT_VIEW__",
                "__PRESSURE_DIGESTS__",
            )
        ):
            raise ValueError("invalid home template")
        template = template.replace("__ATTEMPTS_HASH__", sha(attempts))
        if (
            template.count(
                f'<span class="tag">{trial_release.label(trial_release.CURRENT)}</span>'
            )
            != 1
        ):
            raise ValueError("wrong home release")
        template = template.replace(
            "__RESULT_VIEW__", (HERE / "trial_result.js").read_text(encoding="utf8")
        )
        digests = [
            [r["fingerprint"] for r in pressure[k]] for k in trial_pressure.COLUMNS
        ]
        template = template.replace("__PRESSURE_DIGESTS__", json.dumps(digests))
        template = template.replace(
            "__GUIDE_VIEW__", (HERE / "trial_guide.js").read_text(encoding="utf8")
        )
        template = template.replace(
            "__STAGE_TABLE__", base64.b64encode(all_stages_csv(samples)).decode("ascii")
        )
        template = template.replace(
            "__CONTACT__", json.dumps(contact_pair(samples), ensure_ascii=False)
        )
        template = template.replace(
            "__INPUT_VIEW__", (HERE / "trial_inputs.js").read_text(encoding="utf-8")
        )
        template = template.replace(
            "__MOVEMENT_VIEW__", (HERE / "trial_movement.js").read_text(encoding="utf8")
        )
        payload = json.dumps(
            samples, ensure_ascii=False, allow_nan=False, separators=(",", ":")
        )
        (root / "index.html").write_bytes(
            template.replace("__SAMPLES__", payload.replace("<", r"\u003c")).encode()
        )
        readme = HERE / "trial_readme.ja.txt"
        version = readme.read_text(encoding="utf8").splitlines()[0].split("検証ベータ ")[-1]
        for filename, marker in (
            ("trial_home.html", "<b>検証ベータ " + version + "</b>"),
            ("trial_validation.html", "検証ベータ " + version + "</title>"),
            ("TrialLauncher.cs", '検証ベータ ' + version + '";'),
        ):
            if marker not in (HERE / filename).read_text(encoding="utf8"):
                raise ValueError("Beta version mismatch in " + filename)
        shutil.copyfile(readme, root / "はじめに.txt")
        trial_slope.include(SLOPE, root / "slope")
        trial_contact.include(root / "contact")
        (root / "material.html").write_bytes(material_page())
        (root / "tangent.html").write_bytes(tangent_page())
        (root / "seam.html").write_bytes(trial_seam.render(samples))
        (root / "joint.html").write_bytes(trial_joint.render(root))
        (root / "sheet.html").write_bytes(trial_sheet.render(samples))
        (root / "strain.html").write_bytes(trial_strain.render(samples))
        (root / "volume.html").write_bytes(trial_volume.render(samples))
        (root / "pressure.html").write_bytes(trial_pressure.render(pressure))
        (root / "validation.html").write_bytes(trial_validation.render())
        build_launcher(root, samples, compiler, pressure)
        # Exercise the actual launcher on fresh elastic and plastic decks.
        # The synthetic results stay outside the five packaged examples.
        trial_elastic.verify(root, Path(tmp) / "elastic-check")
        trial_plastic.verify(root, Path(tmp) / "plastic-check")
        zip_path = root.with_suffix(".zip")
        with zipfile.ZipFile(zip_path, "x", zipfile.ZIP_DEFLATED) as bundle:
            for path in sorted(root.rglob("*")):
                if path.is_file():
                    bundle.write(path, path.relative_to(tmp))
        with zipfile.ZipFile(zip_path) as bundle:
            if bundle.testzip() is not None:
                raise ValueError("zip verification failed")
        # Both renames stay on the same Windows volume and refuse existing paths.
        root.rename(out)
        zip_path.rename(archive)
    print(
        f"{len(samples)} samples / {sum(len(s['frames']) for s in samples)} frames: {archive}"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("jobs", type=Path)
    cli.add_argument("solver", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--compiler",
        type=Path,
        default=Path(os.getenv("WINDIR", "C:/Windows"))
        / "Microsoft.NET/Framework64/v4.0.30319/csc.exe",
    )
    args = cli.parse_args()
    pack(
        args.jobs.resolve(),
        args.solver.resolve(),
        args.output.resolve(),
        args.compiler.resolve(),
    )
