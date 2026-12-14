"""Build an offline comparison of fixed gravity trials and the diagnostic load projection."""

import argparse
import json
from pathlib import Path

from bridge_limit_audit import PROFILE, inspect, read_profile
from bridge_scan import inspect as inspect_scan
from bridge_scan import read_scan
from bridge_step import H
from compare import load, require
from experiment import HERE

PAGE = HERE / "equilibrium.html"
TEMPLATE = HERE / "bridge_profile.html.in"


def collect():
    sets = []
    for index in (4082, 4083, 4084):
        scan = inspect_scan(*read_scan(index=index), index=index)
        require(scan == load(HERE / f"scan-{index}" / "summary.json"), "changed search")
        points = []
        for i, path in enumerate(scan["paths"], 1):
            for p in path["points"]:
                result = (
                    "accepted"
                    if p["step"] == scan["paths"][-1]["points"][-1]["step"]
                    else p["status"]
                )
                points.append(
                    [
                        i,
                        p["index"] + 1,
                        p["factor"],
                        result,
                        p["force"],
                        p["along_kn"],
                        p["transverse"],
                    ]
                )
        require(sum(r[3] == "accepted" for r in points) == 1, "unique accepted step")
        sets.append(
            {
                "index": index,
                "points": points,
                "trials": sum(p["evaluations"] for p in scan["paths"]),
                "hash": scan["accepted"],
            }
        )
    curve = inspect(*read_profile())
    require(
        curve == load(PROFILE / "summary.json") and curve["parent"] == sets[0]["hash"],
        "different force profile",
    )
    rows = []
    for p in curve["points"]:
        valid = p["status"] == "transverse"
        rows.append(
            [
                1,
                p["index"] + 1,
                p["factor"],
                p["status"],
                p["force"],
                p["gravity"] / H if valid else None,
                p["adjusted"] if valid else None,
            ]
        )
    sets.append(
        {
            "index": 4083,
            "points": rows,
            "trials": curve["attempts"],
            "hash": curve["parent"],
        }
    )
    return sets


def render(data):
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False)
    source = TEMPLATE.read_text(encoding="utf8")
    require(
        source.count("__DATA__") == 1 and "<" not in raw, "invalid data or template"
    )
    return source.replace("__DATA__", raw).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    args = cli.parse_args()
    data = collect()
    page = render(data)
    if args.check:
        require(args.output.read_bytes() == page, "changed page")
    else:
        with args.output.open("xb") as stream:
            stream.write(page)
    print([len(s["points"]) for s in data])
