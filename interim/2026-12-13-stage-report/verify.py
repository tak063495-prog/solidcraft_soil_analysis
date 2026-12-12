"""Verify the frame values, pages and CSV in a saved single-file report."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np


def digest(data):
    return hashlib.sha256(data).hexdigest()


def unpack(path):
    text = path.read_text(encoding="utf-8")
    marker = '<script id="report" type="application/json">'
    assert text.count(marker) == 1
    return json.loads(text.split(marker)[1].split("</script>", 1)[0])


def inspect(job, report, folders):
    data = unpack(report)
    raw = job / "stage-results.json"
    assert data["result"] == digest(raw.read_bytes())
    assert data["review"] == digest((job / "stage-review.json").read_bytes())
    assert data["solver"] == digest((job / "solver/soil-fem-3d.exe").read_bytes())
    run = json.loads(raw.read_bytes())
    records = json.loads((job / "stage-verification.json").read_bytes())["frames"]
    mesh = json.loads(
        (
            job
            / (
                "ground/mesh.json"
                if (job / "ground/mesh.json").is_file()
                else "mesh.json"
            )
        ).read_bytes()
    )
    cells = np.array(mesh.get("tetrahedra10") or mesh["tetrahedra"])
    assert data["schema"] == "soil-fem-stage-report/1"
    paths = {
        "断面図": job / "stage-section.html",
        "試行履歴": job / "stage-diagnostics.html",
    }
    if "joint_integration_points" in run:
        paths["接触面"] = job / "joint-review.html"
    for label, folder in folders.items():
        paths[label] = folder / "index.html"
    pages = data["pages"]
    assert len(pages) == len(paths)
    assert {p["label"] for p in pages} == set(paths)
    for p in pages:
        assert p["html"].encode() == paths[p["label"]].read_bytes()
    expected = {"stage-summary.csv"}
    if data["bodies"]:
        expected.add("stage-bodies.csv")
    assert set(data["csv"]) == expected
    for key, content in data["csv"].items():
        assert content.encode() == (job / key).read_bytes()
    summary = list(csv.DictReader(io.StringIO(data["csv"]["stage-summary.csv"])))
    largest = 0.0
    for i, (frame, row, result, proof) in enumerate(
        zip(data["frames"], summary, run["frames"], records, strict=True)
    ):
        assert result["name"] == frame["name"] and frame["frame_index"] == i
        for k, v in row.items():
            assert (frame[k] is None and v == "") or float(v) == frame[k]
        state = result["state"]
        active = np.asarray(state["active_elements"])
        ids = np.unique(cells[active])
        assert (
            frame["active_nodes"] == len(ids)
            and frame["active_elements"] == active.sum()
        )
        u = np.asarray(state["displacement_m"])[ids] * 1000.0
        lengths = np.linalg.norm(u, axis=1)
        peak, low = frame["max_total_norm_node"], frame["min_total_z_node"]
        assert peak in ids and low in ids
        for expected, actual in (
            (max(lengths), frame["max_total_norm_mm"]),
            (min(u[:, 2]), frame["min_total_z_mm"]),
            (lengths[np.searchsorted(ids, peak)], frame["max_total_norm_mm"]),
            (u[np.searchsorted(ids, low), 2], frame["min_total_z_mm"]),
        ):
            err = abs(expected - actual)
            assert math.isfinite(err) and err <= 1e-10, (i, expected, actual)
            largest = max(largest, float(err))
        residual = proof.get(
            "independent_force_residual", proof.get("relative_force_residual")
        )
        assert residual == frame["independent_relative_force_residual"]
    return {
        "source_sha256": data["result"],
        "report_sha256": digest(report.read_bytes()),
        "bytes": report.stat().st_size,
        "frames": len(summary),
        "sections": [p["label"] for p in pages],
        "csv": sorted(data["csv"]),
        "max_absolute_displacement_difference_mm": largest,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--profile", type=Path, action="append", default=[])
    parser.add_argument("--stress-dir", type=Path)
    parser.add_argument("--mcc-dir", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("enable assertions")
    folders = {f"測線 {i + 1}": p for i, p in enumerate(args.profile)}
    for kind, name in (("stress", "応力経路"), ("mcc", "修正 Cam Clay")):
        path = getattr(args, kind + "_dir") or args.job / kind
        if path.exists():
            folders[name] = path
    print(
        json.dumps(
            inspect(args.job, args.report, folders), ensure_ascii=False, indent=2
        )
    )
