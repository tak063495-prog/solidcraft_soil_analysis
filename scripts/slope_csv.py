"""Export element fields or mid-plane displacements from a saved slope view."""

import argparse
import csv
import io
import json
import math
import re
from pathlib import Path

from slope_section import render, require

PREFIX = ["generation", "from_progress", "progress", "accepted", "rejected"]
ELEMENTS = [
    "element",
    "center_x_m",
    "center_y_m",
    "center_z_m",
    "max_eq_plastic_microstrain",
    "max_growth_microstrain_per_pct",
    "nonelastic_points",
    "mean_effective_compression_kpa",
    "node0",
    "node1",
    "node2",
    "node3",
]
NODES = ["node", "x_m", "y_m", "z_m", "ux_mm", "uz_mm", "norm_xz_mm"]


def numbers(row, n):
    return len(row) == n and all(
        type(x) in (int, float) and math.isfinite(x) for x in row
    )


def load(folder):
    """Read plain data, never execute the page. Compare the full summary pair."""
    page = (folder / "index.html").read_text(encoding="utf8")
    _, marker, tail = page.partition('<script id="data" type="application/json">')
    require(marker, "missing slope data")
    data = json.loads(tail.split("</script>", 1)[0])
    require(page == render(data), "changed section page")
    saved = json.loads((folder / "snapshots.json").read_bytes())
    info, view, frames = data["info"], data["view"], data["frames"]
    stopped = info["schema"] == "soil-fem-slope-snapshot/3"
    terminal = stopped or info["schema"] == "soil-fem-slope-snapshot/2"
    require(
        (terminal or info["schema"] == "soil-fem-slope-snapshot/1") and frames,
        "invalid snapshot",
    )
    require(
        not terminal or (len(frames) >= 2 and "milestones" not in saved),
        "invalid terminal series",
    )
    if "milestones" in saved:
        previous = 0
        for entry, frame in zip(saved.pop("milestones"), frames, strict=True):
            s = frame["summary"]
            targets = entry["targets_percent"]
            require(
                entry["generation"] == s["generation"]
                and entry["progress"] == s["progress"]
                and targets
                and targets == sorted(set(targets))
                and previous < targets[0] / 100 <= targets[-1] / 100 <= s["progress"],
                "invalid milestones",
            )
            previous = s["progress"]
        pending = saved.pop("pending_percent")
        require(
            pending == sorted(set(pending))
            and all(previous < p / 100 < 1 for p in pending),
            "invalid pending targets",
        )
    require(
        saved == {**info, "snapshots": [f["summary"] for f in frames]},
        "summary mismatch",
    )
    require(
        all(re.fullmatch("[a-f0-9]{64}", info[k]) for k in ("mesh_sha256", "job_id")),
        "invalid identity",
    )
    require(
        numbers([view["y_m"], view["area_m2"]], 2)
        and view["y_m"] == info["y_m"]
        and view["area_m2"] == info["area_m2"],
        "invalid plane",
    )
    nodes = view["nodes"]
    require(
        len(nodes) == info["midpoint_nodes"]
        and all(
            numbers(r, 3) and type(r[0]) is int and 0 <= r[0] < info["nodes"]
            for r in nodes
        ),
        "invalid node geometry",
    )
    lookup = {i: (x, z) for i, x, z in nodes}
    require(
        len(lookup) == len(nodes) and list(lookup) == sorted(lookup),
        "duplicate or unordered nodes",
    )
    cells = view["polygons"]
    require(
        len(cells) == info["elements"]
        and {i for row in cells for i in row} == set(lookup),
        "different section topology",
    )
    areas = []
    for row in cells:
        require(
            len(row) in (3, 4)
            and len(set(row)) == len(row)
            and all(type(i) is int for i in row),
            "invalid polygon",
        )
        x, z = lookup[row[0]]
        pts = [(lookup[i][0] - x, lookup[i][1] - z) for i in row]
        area = (
            sum(
                a[0] * b[1] - b[0] * a[1]
                for a, b in zip(pts, pts[1:] + pts[:1], strict=True)
            )
            / 2
        )
        require(area > 0, "invalid polygon area")
        areas.append(area)
    require(
        math.isclose(math.fsum(areas), info["area_m2"], rel_tol=1e-11),
        "section area mismatch",
    )
    previous = generation = accepted = 0
    for index, f in enumerate(frames):
        s, fields, vectors = f["summary"], f["fields"], f["vectors"]
        final = terminal and index == len(frames) - 1
        if final:
            require(
                s["generation"] == ("stopped" if stopped else "final")
                and all(
                    re.fullmatch("[0-9a-f]{64}", s[k])
                    for k in ("sha256", "progress_sha256")
                )
                and "run_sha256" not in s,
                "invalid terminal frame",
            )
            if stopped:
                require(
                    numbers([s["progress"], s["failed_target"], s["residual"]], 3)
                    and 0 < s["progress"] < s["failed_target"] <= 1
                    and s["residual"] >= 0
                    and type(s["rejected"]) is int
                    and s["rejected"] > 0
                    and isinstance(s["failure_reason"], str)
                    and s["failure_reason"]
                    and "physical_residual" not in s,
                    "invalid stopped frame",
                )
            else:
                require(
                    s["progress"] == 1
                    and numbers([s["physical_residual"]], 1)
                    and s["physical_residual"] >= 0,
                    "invalid terminal frame",
                )
        else:
            require(
                type(s["generation"]) is int
                and generation < s["generation"]
                and s["progress"] < 1,
                "invalid order",
            )
        require(
            numbers([s[k] for k in PREFIX[1:]], 4)
            and previous == s["from_progress"]
            and previous < s["progress"]
            and type(s["accepted"]) is int
            and accepted < s["accepted"],
            "invalid order",
        )
        accepted = s["accepted"]
        require(
            len(fields) == len(cells)
            and all(
                numbers(r, 4) and min(r[:3]) >= 0 and r[2] <= 27 and int(r[2]) == r[2]
                for r in fields
            ),
            "invalid element data",
        )
        require(
            len(vectors) == len(nodes) and all(numbers(v, 2) for v in vectors),
            "invalid displacements",
        )
        require(
            sum(r[2] for r in fields) == s["points"] - s["return_counts"]["elastic"]
            and s["points"] == 27 * len(cells),
            "return counts differ",
        )
        for k, key in enumerate(("peak", "growth")):
            peak = s[key]
            i = max(range(len(fields)), key=lambda j: fields[j][k])
            require(
                i == peak["element"]
                and math.isclose(fields[i][k], 1e6 * peak["value"], rel_tol=1e-13),
                "maximum mismatch",
            )
        previous, generation = s["progress"], s["generation"]
    return data


def rows(data, nodes=False, ids=None):
    view = data["view"]
    lookup = {i: (x, z) for i, x, z in view["nodes"]}
    cells = view["polygons"]
    valid = set(lookup if nodes else range(len(cells)))
    chosen = valid if ids is None else set(ids)
    require(
        chosen and chosen <= valid and (ids is None or len(chosen) == len(ids)),
        "unknown or duplicate section ID",
    )
    yield PREFIX + (NODES if nodes else ELEMENTS)
    for frame in data["frames"]:
        header = [frame["summary"][k] for k in PREFIX]
        if nodes:
            for (i, x, z), v in zip(view["nodes"], frame["vectors"], strict=True):
                if i in chosen:
                    yield [*header, i, x, view["y_m"], z, *v, math.hypot(*v)]
        else:
            for i in sorted(chosen):
                cell = cells[i]
                x, z = [
                    math.fsum(lookup[j][a] for j in cell) / len(cell) for a in range(2)
                ]
                strain, growth, active, mean = frame["fields"][i]
                yield [
                    *header,
                    i,
                    x,
                    view["y_m"],
                    z,
                    strain,
                    growth,
                    int(active),
                    mean,
                    *cell,
                    *([""] * (4 - len(cell))),
                ]


def write_rows(path, records, check):
    require(path.suffix.lower() == ".csv", "expected a CSV output")
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    for n, row in enumerate(records):
        writer.writerow(row)
    raw = buf.getvalue().encode("ascii")
    if check:
        require(path.read_bytes() == raw, "CSV differs")
    else:
        with path.open("xb") as f:
            f.write(raw)
    return n


def export(folder, path, *, nodes=False, ids=None, check=False):
    return write_rows(path, rows(load(folder), nodes, ids), check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--nodes",
        action="store_true",
        help="export mid-plane node IDs instead of element IDs",
    )
    cli.add_argument(
        "--ids", type=int, nargs="+", help="restrict to these original IDs"
    )
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    try:
        count = export(
            args.folder, args.output, nodes=args.nodes, ids=args.ids, check=args.check
        )
    except (ValueError, OSError, TypeError, KeyError, IndexError, OverflowError) as e:
        cli.error(str(e))
    print(f"{count} rows")
