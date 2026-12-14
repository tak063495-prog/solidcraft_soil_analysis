"""Locate the recontact steps behind C-01 changes in cumulative dissipation."""

import argparse
import csv
import io
import json
import math
from pathlib import Path

import numpy as np
from assess import Fields
from boundary_reaction import dyadic
from closed_comparison import (
    GROUND,
    GROUND_SHA,
    HERE,
    MESH,
    MESH_SHA,
    bundle,
    paired_study,
)
from step_memory import (
    FIELD,
    GRID,
    LEVELS,
    POINTS,
    STAGES,
    extract,
    measure,
    read,
    require,
    save,
    sha,
)

SOURCES = {
    "original": "314ced278ca7088fe7931d8fe9016674660e7df6d8122d785e11209be71ca986",
    "opening-90": "633f387e01f8ab6f1dbeb61209aaffe80178834807f166b05b521a51b5dfcf7d",
    "opening-80": "21175badb7cc85efea56a41ecdc87eb113c44497527132b63b41cfdf189b38d5",
    "alternate": "171770a309e1dc9e2b8f3143bb110ed37862df3a6738e0d88df9bf6abba3ca43",
}
PAIRS = ("coarse", "fine")


def largest(row, *, start=0):
    index = max(range(len(row)), key=lambda i: abs(row[i]))
    return index + start if row[index] else None


def allocate(values, unit, *, skip=0):
    """Split Δ||A-B||². Retain earlier increments even for a later observation window."""
    require(
        values.dtype == object
        and values.ndim == 4
        and values.shape[:2] == (2, 2)
        and values.shape[2] >= 2
        and 0 <= skip < values.shape[2] - 1
        and values.shape[3] > 0
        and unit > 0
        and unit & (unit - 1) == 0,
        "invalid integer histories",
    )
    require(np.array_equal(values[0, :, 0], values[1, :, 0]), "different initial work")
    require(
        (values >= 0).all() and (np.diff(values, axis=2) >= 0).all(),
        "decreasing cumulative work",
    )
    gaps = values[:, 0, 1:] - values[:, 1, 1:]
    gaps[:, :skip] = 0
    a, b = gaps
    weight = a + b
    visible = (b - a) * weight
    tail = weight[::-1].cumsum(axis=0)[::-1]
    source = np.diff(values[1] - values[0], axis=1)
    attributed = np.stack([source[0] * tail, -source[1] * tail])
    denominator = unit**2
    before = sum((a * a).flat)
    after = sum((b * b).flat)
    change = after - before
    per_point = attributed.sum(axis=(0, 1))
    require(
        np.array_equal(per_point, visible.sum(axis=0)) and sum(per_point) == change,
        "unbalanced point decomposition",
    )
    by_level = attributed.sum(axis=(1, 2))
    temporal = attributed.sum(axis=2).T
    seen = visible.sum(axis=1)
    origin = temporal.sum(axis=1)
    summary = {
        "before": math.sqrt(before / denominator),
        "after": math.sqrt(after / denominator),
        "squared_change": change / denominator,
        "denominator_power": denominator.bit_length() - 1,
        "numerators": {"total": str(change), "levels": list(map(str, by_level))},
        "level_terms": [x / denominator for x in by_level],
        "point_terms": [x / denominator for x in per_point],
        "largest_origin": largest(origin, start=1),
        "largest_observation": largest(seen, start=1),
        "largest_point": largest(per_point),
    }
    return summary, [
        [x / denominator, y / denominator, (x + y) / denominator, z / denominator]
        for (x, y), z in zip(temporal, seen, strict=True)
    ]


def integrate(values, unit, weights):
    """Retain exact area weights, convert from kPa m times m² to J."""
    require(
        weights.ndim == 1 and len(weights) == values.shape[-1] and (weights > 0).all(),
        "invalid quadrature",
    )
    area, scale = dyadic(weights)
    result = (values @ area) * 1000
    return result[..., None], unit * scale


def analyze(table, weights, first):
    require(
        table.shape == (2, 3, GRID + 1, POINTS)
        and table.dtype == np.float64
        and 1 <= first <= GRID
        and np.array_equal(table[0, :, :first], table[1, :, :first]),
        "invalid common prefix",
    )
    densities, unit = dyadic(table)
    energy, scale = integrate(densities, unit, weights)
    result = {"full_grid": first, "pairs": {}}
    entries = []
    for idx, name in enumerate(PAIRS):
        section = slice(idx, idx + 2)
        field, local = allocate(densities[:, section], unit)
        work, integrated = allocate(energy[:, section], scale)
        end = energy[:, section, -1, 0]
        work["endpoint_finer_minus_coarser_j"] = [(b - a) / scale for a, b in end]
        for series in (local, integrated):
            require(all(not any(t) for t in series[: first - 1]), "early contribution")
        result["pairs"][name] = {"density": field, "integral": work}
        for i in range(first - 1, GRID):
            entries.append([name, i + 1, *local[i], *integrated[i]])
    return result, entries


def study(parent, work):
    require(
        sha(MESH) == MESH_SHA
        and sha(GROUND) == GROUND_SHA
        and STAGES[3] == "recontact",
        "different model",
    )
    model = Fields(work, GRID, "native").study.prior
    mesh = read(MESH)
    inputs = bundle()
    report = {"grid": GRID, "levels": list(LEVELS), "mesh": MESH_SHA, "routes": {}}
    rows = []
    for route, digest in SOURCES.items():
        path = HERE / (
            "weighted-step.json"
            if route == "original"
            else f"weighted-{route}-report.json"
        )
        require(sha(path) == digest, "changed report")
        after = read(path)
        ident, before, controls, targets = paired_study(parent, work, after)
        require(
            ident == route and after["build"]["proposal"] == "slip-weight-4",
            "different proposal",
        )
        old, new = extract(before, controls), extract(after, targets)
        for data, source in ((old, before), (new, after)):
            measure(data, source["fields"][FIELD])
        require(
            np.array_equal(old[:, : 3 * GRID], new[:, : 3 * GRID]),
            "different work through opening",
        )
        op = model.operators(
            mesh, read(GROUND), json.loads(inputs[f"{route}-n256.json"]), "cut"
        )
        weights = op.system.weight
        require(
            len(weights) == POINTS
            and abs(math.fsum(weights) - 1.0) < 1e-14
            and np.array_equal(weights, [p["weight_m2"] for p in op.system.points]),
            "wrong contact area",
        )
        if route == "original":
            report["weights_m2"] = weights.tolist()
        require(weights.tolist() == report["weights_m2"], "different quadrature")
        full = {after["levels"][str(n)]["step_check"]["full_grid"] for n in LEVELS}
        require(len(full) == 1, "different closure times")
        window = slice(3 * GRID - 1, 4 * GRID)
        result, intervals = analyze(
            np.stack([old[:, window], new[:, window]]), weights, full.pop()
        )
        for name in PAIRS:
            info = result["pairs"][name]["density"]
            for tag, score in (("before", before), ("after", after)):
                expected = score["fields"][FIELD]["by_stage"]["recontact"][
                    name + "_norm"
                ]
                require(
                    math.isclose(info[tag], expected, rel_tol=1e-13), "original metric"
                )
        if route == "alternate":
            require(
                result == report["routes"]["original"]["result"],
                "different shared recontact",
            )
        report["routes"][route] = {
            "baseline": after["baseline_sha256"],
            "weighted": digest,
            "result": result,
        }
        rows.extend([[route, *row] for row in intervals])
    return report, table_csv(rows)


def table_csv(rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    header = ["route", "pair", "grid_end"]
    for unit in ("kpa_m_squared", "j_squared"):
        header.extend(
            [
                f"{name}_{unit}"
                for name in ("coarser_origin", "finer_origin", "sum_origin", "observed")
            ]
        )
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("parent", "work", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data, table = study(args.parent, args.work)
    report = args.output.with_suffix(".json")
    intervals = args.output.with_suffix(".csv")
    if args.check:
        require(
            data == read(report) and intervals.read_text(encoding="utf8") == table,
            "changed report",
        )
    else:
        require(not report.exists() and not intervals.exists(), "use a new output")
        save(report, data)
        with intervals.open("x", encoding="utf8", newline="") as stream:
            stream.write(table)
    print(len(data["routes"]), "paths,", len(table.splitlines()) - 1, "intervals")


if __name__ == "__main__":
    main()
