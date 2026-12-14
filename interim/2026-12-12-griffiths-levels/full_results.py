"""Build the offline Griffiths result summary from both checked interactive reports."""

import argparse
import hashlib
import html
import io
import math
import re
import zipfile
from pathlib import Path

from audit_level import HERE, sha
from audit_managed import require
from full_errors import FULL, HALF
from full_errors import PAGE as ERRORS
from full_errors import build as error_data
from full_errors import render as render_errors
from full_view import PAGE as HISTORY
from full_view import build as history_data
from full_view import render as render_history
from secant_path import read

PAGE = HERE / "full-results.html"
TEMPLATE = HERE / "full-results.template.html"
COST = FULL.with_suffix(".cost.json")
STEPS = FULL.with_suffix(".steps.json")
BOUNDS = FULL.with_suffix(".bounds.json")
MATERIAL = FULL.with_suffix(".material.json")
PREFIX = "SolidCraft-Griffiths/"


def indicators(metrics):
    depths = metrics["displacement_sample_relative_L2_per_depth"]
    require(set(depths) == {"0.0", "0.5", "1.0"}, "wrong depth set")
    require(
        all(
            math.isfinite(v) and v >= 0
            for v in (
                *depths.values(),
                metrics["maximum_displacement_error_over_reference_max"],
                metrics["depth_displacement_variation_over_max"],
            )
        ),
        "invalid displacement metric",
    )
    values = (
        max(depths.values()),
        metrics["maximum_displacement_error_over_reference_max"],
        metrics["depth_displacement_variation_over_max"],
    )
    require(
        metrics["displacement_sample_relative_L2_limit"] == 0.05
        and metrics["five_percent_verdict"] == ("pass" if values[0] <= 0.05 else "fail")
        and metrics["maximum_displacement_error_passed"] is (values[1] <= 0.1)
        and metrics["depth_variation_passed"] is (values[2] <= 0.01),
        "inconsistent targets",
    )
    return values


def summary(cases, last, bound, cost, steps):
    require(
        last["source"] == "final"
        and last["gravity"] == 1
        and last["metrics"] == cases["full"]["metrics"]
        and last["audit"]
        == cases["full"]["audit"]
        == bound["source_sha256"]
        == cost["audit_sha256"]
        and last["material"]["half_audit_sha256"] == cases["reflected"]["audit"]
        and bound["generation"] == cost["generation"] == "final"
        and bound["benchmark_verdict"] is None
        and bound["prisms"] == 1600
        and bound["tetrahedra"] == 9600
        and cost["hold"]["outcome"] == "accepted"
        and cost["hold"]["solves"] == 0
        and cost["hold"]["start"] == cost["hold"]["target"] == 1
        and cost["hold"]["iterations"] == 0
        and 0 <= cost["max_linear_residual"] <= 1e-10
        and 0 <= last["residual"] <= 1e-8
        and len(cost["gravity"]) == last["accepted"] + last["rejected"]
        and sum(s["outcome"] == "accepted" for s in cost["gravity"]) == last["accepted"]
        and cost["gravity"][-1]["outcome"] == "accepted"
        and cost["gravity"][-1]["target"] == 1
        and steps["gravity_force_limit"] == 1e-8
        and steps["matched_accepted"] <= last["accepted"]
        and last["same_steps"] == (steps["first_different_step"] is None)
        and (
            not last["same_steps"]
            or (
                steps["matched_accepted"] == last["accepted"]
                and steps["matched_attempts"] == len(cost["gravity"])
            )
        ),
        "inconsistent held results",
    )
    result = {}
    for key in ("one", "reflected", "full"):
        for mode, value in zip(
            ("l2", "max", "gap"), indicators(cases[key]["metrics"]), strict=True
        ):
            result[key + "_" + mode] = f"{100 * value:.4f}%"
    for mode, value, limit in zip(
        ("l2", "max", "gap"),
        indicators(last["metrics"]),
        (0.05, 0.10, 0.01),
        strict=True,
    ):
        result[mode + "_label"] = "目標内" if value <= limit else "未達"
        result[mode + "_style"] = "pass" if value <= limit else "fail"
    inside = bound["supplemental_1pct"]
    require(
        inside["within"] + len(inside["unresolved"]) + len(inside["exceeded"]) == 1600,
        "incomplete prism assessment",
    )
    result.update(
        {
            "within": f"{inside['within']:,}",
            "unresolved": len(inside["unresolved"]),
            "exceeded": len(inside["exceeded"]),
            "cap": f"{bound['depth_limit_pm_floor'] / 1e6:.6f}",
            "upper": f"{bound['peak']['rounded_mesh_ceil_pm'] / 1e6:.6f}",
            "gap_um": f"{max(cases['full']['gap_um']):.6f}",
            "accepted": last["accepted"],
            "rejected": last["rejected"],
            "residual": f"{last['residual']:.4e}",
            "difference": f"{1000 * last['material']['against_reflection']['max_displacement_mm']:.6f}",
            "count": sum(result[k + "_style"] == "pass" for k in ("l2", "max", "gap")),
            "source": last["audit"],
        }
    )
    return result


def map_svg(sites, gaps):
    """Plot only the original 661 sites, with the same scale on both axes."""
    require(
        len(sites) == len(gaps) == 661
        and all(math.isfinite(g) and g >= 0 for g in gaps),
        "invalid comparison sites",
    )
    i = max(range(len(gaps)), key=gaps.__getitem__)
    largest = gaps[i]
    pieces = [
        '<svg viewBox="0 0 540 197" role="img" aria-label="参照節点ごとの奥行き差。横軸 x、縦軸 z。単位は m">'
    ]
    for x in (0, 10, 20, 30):
        pieces.append(
            f'<path d="M{34 + 15 * x} 17v150"/><text x="{34 + 15 * x}" y="188">{x}</text>'
        )
    for z in (0, 5, 10):
        pieces.append(
            f'<path d="M34 {167 - 15 * z}h480"/><text x="13" y="{171 - 15 * z}">{z}</text>'
        )
    for j, ((x, z), g) in enumerate(zip(sites, gaps, strict=True)):
        require(0 <= x <= 32 and 0 <= z <= 10, "site outside slope")
        t = math.sqrt(g / (largest or 1))
        color = "#" + "".join(
            f"{round(a + t * (b - a)):02x}"
            for a, b in zip((188, 220, 216), (0, 79, 103), strict=True)
        )
        if j == i:
            color = "#c55215"
        pieces.append(
            f'<circle cx="{34 + 15 * x:.3f}" cy="{167 - 15 * z:.3f}" r="3.35" fill="{color}"><title>節点 {j + 1}　{g:.6f} µm</title></circle>'
        )
    x, z = sites[i]
    pieces.append(
        f'<circle cx="{34 + 15 * x:.3f}" cy="{167 - 15 * z:.3f}" r="7" stroke="#b3470e" stroke-width="2" fill="none"/></svg>'
    )
    return "".join(pieces), i + 1


def render(values, chart):
    template = TEMPLATE.read_text(encoding="utf8")
    require(template.count("<!--SLOPE-->") == 1, "missing site map")
    template = template.replace("<!--SLOPE-->", chart)
    require(
        set(re.findall(r"@@(\w+)@@", template)) == set(values), "wrong summary fields"
    )
    return re.sub(
        r"@@(\w+)@@", lambda m: html.escape(str(values[m[1]])), template
    ).encode()


def documents():
    history = history_data(8, terminal=True)
    errors = error_data(full=True)
    require(
        render_history(history) == HISTORY.read_bytes()
        and render_errors(errors) == ERRORS.read_bytes(),
        "changed interactive report",
    )
    cost, steps = read(COST), read(STEPS)
    audit = read(FULL)
    require(
        steps["full_cost_sha256"] == sha(COST)
        and steps["half_cost_sha256"] == sha(HERE / "fine-cost.json")
        and cost["job_id"] == audit["job_id"]
        and cost["progress_prefix_sha256"] == audit["full"]["source"]["progress_sha256"]
        and audit["benchmark_verdict"] is None,
        "unverified calculation history",
    )
    values = summary(errors["cases"], history["frames"][-1], read(BOUNDS), cost, steps)
    chart, values["node"] = map_svg(errors["xz"], errors["cases"]["full"]["gap_um"])
    return {
        "index.html": render(values, chart),
        HISTORY.name: HISTORY.read_bytes(),
        ERRORS.name: ERRORS.read_bytes(),
        **{
            "records/" + p.name: p.read_bytes()
            for p in (
                FULL,
                FULL.with_suffix(".bin.gz"),
                COST,
                STEPS,
                BOUNDS,
                MATERIAL,
                HALF,
                HERE / "fine-cost.json",
            )
        },
    }


def archive(docs):
    entries = dict(docs)
    entries["SHA256.txt"] = "".join(
        f"{hashlib.sha256(raw).hexdigest()}  {name}\n" for name, raw in docs.items()
    ).encode()
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as z:
        for name, raw in entries.items():
            info = zipfile.ZipInfo(PREFIX + name)
            info.create_system = 0
            z.writestr(info, raw, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    data = out.getvalue()
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        require(
            z.namelist() == [PREFIX + n for n in entries]
            and all(z.read(PREFIX + n) == v for n, v in entries.items()),
            "archive round-trip failed",
        )
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zip", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    files = documents()
    outputs = {PAGE: files["index.html"]}
    if args.zip:
        require(args.zip.suffix == ".zip", "zip filename required")
        outputs[args.zip] = archive(files)
    for p, content in outputs.items():
        if not args.check and not p.exists():
            with p.open("xb") as f:
                f.write(content)
        require(p.read_bytes() == content, "changed output: " + str(p))
        print(p.name, len(content), hashlib.sha256(content).hexdigest())
