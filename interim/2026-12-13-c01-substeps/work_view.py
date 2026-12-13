"""Package the signed work and reaction contributions in one offline page."""

import argparse
import csv
import json
import math
from pathlib import Path

from work_origins import GRID, HERE, PAIRS, SOURCES, read, require

TEMPLATE = HERE / "work-view.template.html"
PAGE = HERE / "work-view.html"


def agree(actual, expected):
    require(
        math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-25),
        "different contribution total",
    )


def payload():
    archive = read(HERE / "work-origins.json")
    require(archive["grid"] == GRID and archive["levels"] == [256, 512, 1024], "grid")
    with (HERE / "work-origins.csv").open(encoding="utf8", newline="") as file:
        entries = list(csv.DictReader(file))
    covered = 0
    out = {}
    for route, digest in SOURCES.items():
        item = archive["routes"][route]
        source = read(
            HERE
            / (
                "weighted-comparison.json"
                if route == "original"
                else f"weighted-{route}-comparison.json"
            )
        )
        require(
            item["baseline"] == source["base_sha256"]
            and item["weighted"] == digest == source["capped_sha256"],
            "different comparisons",
        )
        result = item["result"]
        paths = {}
        for idx, pair in enumerate(PAIRS):
            subset = [e for e in entries if e["pair"] == pair and e["route"] == route]
            covered += len(subset)
            summary = result["pairs"][pair]
            norm = pair + "_norm"
            totals = {
                "y": [source[k]["top_y"][norm] * 1e6 for k in ("original", "capped")]
            }
            points = []
            for i, (row, v) in enumerate(
                zip(subset, source["intervals"], strict=True), result["full_grid"]
            ):
                require(i == int(row["grid_end"]) == v["grid"], "misaligned interval")
                entry = {
                    "grid": i,
                    "slip": v["slip_mn2"][idx],
                    "reaction": v["capped_y_mn"][idx] ** 2
                    - v["original_y_mn"][idx] ** 2,
                }
                for key, unit in (
                    ("density", "kpa_m_squared"),
                    ("integral", "j_squared"),
                ):
                    data = [
                        float(row[f"{name}_{unit}"])
                        for name in (
                            "coarser_origin",
                            "finer_origin",
                            "sum_origin",
                            "observed",
                        )
                    ]
                    require(all(math.isfinite(v) for v in data), "nonfinite term")
                    require(
                        abs(sum(data[:2]) - data[2]) <= 1e-14 * sum(map(abs, data[:2])),
                        "unbalanced levels",
                    )
                    entry[key] = data
                points.append(entry)
            require(points[-1]["grid"] == GRID, "incomplete end")
            for key in ("density", "integral"):
                info = summary[key]
                totals[key] = [info["before"], info["after"]]
                for col in (2, 3):
                    agree(
                        math.fsum(e[key][col] for e in points), info["squared_change"]
                    )
                for col in (0, 1):
                    agree(
                        math.fsum(e[key][col] for e in points), info["level_terms"][col]
                    )
            change = source["top_y_change"]
            agree(math.fsum(e["slip"] for e in points), change["slip_mn2"][idx])
            agree(math.fsum(e["reaction"] for e in points), change["total_mn2"][idx])
            agree(totals["y"][1] ** 2 - totals["y"][0] ** 2, change["total_mn2"][idx])
            paths[pair] = {"totals": totals, "points": points}
        if route == "alternate":
            require(paths == out["original"], "changed common recontact")
        else:
            out[route] = paths
    require(covered == len(entries), "unexpected row")
    return out


def render():
    text = TEMPLATE.read_text(encoding="utf8")
    require(text.count("@@DATA@@") == 1, "bad marker")
    return text.replace(
        "@@DATA@@",
        json.dumps(payload(), allow_nan=False, separators=(",", ":")).replace(
            "<", "\\u003c"
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=PAGE)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    page = render()
    if args.check:
        require(page == args.output.read_text(encoding="utf8"), "different work page")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as file:
            file.write(page)
