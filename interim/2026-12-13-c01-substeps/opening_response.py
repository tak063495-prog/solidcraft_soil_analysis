"""Evaluate 80% and 90% closure separately at their own prescribed displacement."""

import argparse
from pathlib import Path

from assess import GRID
from fixed_transfer import MID, NINETY, baseline, location, opening, validated
from mid_reclosure import folder, midpoint
from reaction import evaluate, phases, series
from uniform import HERE, MESH, read, require, save, sha


def study(work):
    mesh = read(MESH)
    require(mesh["units"] == "m-kN-kPa" and len(mesh["nodes"]) == 54, "unexpected mesh")
    reports = {}
    for name, report, record, where, make in (
        ("80", MID, baseline(work), folder, midpoint),
        ("90", NINETY, validated(work), location, opening),
    ):
        states, values = series(work, record, where, make)
        # The same normalized stage coordinate carries different motion on each path.
        # Partition independently, then compare only within each three-level family.
        split = phases(states)
        setting = make(GRID)["stages"]
        goal = setting[1]["target_factor"]
        require(
            setting[1]["name"] == "open"
            and goal == int(name) / 100
            and setting[2]["name"] == "recontact"
            and setting[2]["target_factor"] == 0,
            "unexpected opening or recontact",
        )
        reports[name] = {
            "reference_sha256": sha(report),
            "split": split,
            "target_factor_at_sample": {
                key: goal * (1 - split[key] / GRID) for key in ("first", "full")
            },
            **evaluate(
                values, split, record["fields"]["reaction"]["by_stage"]["recontact"]
            ),
        }
    return {"mesh_sha256": sha(MESH), "samples_per_stage": GRID, "reports": reports}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = study(args.work.resolve())
    out = HERE / "opening-response.json"
    if args.check:
        require(read(out) == result, "different response")
    else:
        save(out, result)
