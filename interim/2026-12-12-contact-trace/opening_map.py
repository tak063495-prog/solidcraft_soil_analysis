"""Build one offline cross-check of the partial opening history with 72 common probes."""

import argparse
import json
from pathlib import Path

from normal_opening import ALPHA
from opening_history import HASHES, geometry, render, replay, table
from pressure_band import render as clipped
from pressure_center import render as pressure
from pressure_resolution import render as resolution

HERE = Path(__file__).resolve().parent


def html():
    report, ledger = render()
    if report != json.loads((HERE / "opening.json").read_bytes()):
        raise ValueError("changed opening report")
    csv = table(ledger)
    if csv.encode() != (HERE / "opening.csv").read_bytes():
        raise ValueError("changed opening history")
    measures, rows = pressure()
    centers = table(rows, all_steps=True)
    if (
        measures != json.loads((HERE / "pressure-center.json").read_bytes())
        or centers.encode() != (HERE / "pressure-center.csv").read_bytes()
    ):
        raise ValueError("changed pressure centers")
    by_step = {(v["side"], v["step"]): v for v in rows}
    if len(by_step) != len(rows):
        raise ValueError("duplicate pressure center")
    bounds, positions = resolution()
    locations = table(positions, all_steps=True)
    if (
        bounds != json.loads((HERE / "pressure-resolution.json").read_bytes())
        or locations.encode() != (HERE / "pressure-resolution.csv").read_bytes()
    ):
        raise ValueError("changed center bounds")
    bands, strips = clipped()
    limits = table(strips, all_steps=True)
    if (
        bands != json.loads((HERE / "pressure-band.json").read_bytes())
        or limits.encode() != (HERE / "pressure-band.csv").read_bytes()
    ):
        raise ValueError("changed clipped pressure bounds")
    for point, row, cut in zip(positions, rows, strips, strict=True):
        if any(
            point[k] != row[k]
            for k in (
                "side",
                "step",
                "stage",
                "anchor",
                "contact_min_kn",
                "contact_max_kn",
            )
        ):
            raise ValueError("different pressure sample")
        row["local"] = point
        if any(cut[k] != row[k] for k in ("side", "step", "stage", "anchor")):
            raise ValueError("different clipped sample")
        row["band"] = cut
    g = geometry()
    result = {
        "powers": ALPHA.tolist(),
        "points": g.positions[:, :2].tolist(),
        "csv": csv,
        "centers": centers,
        "locations": locations,
        "limits": limits,
    }
    for side in HASHES:
        _, _, coeff, _, _, _ = replay(side, g)
        result[side] = [
            {
                **row,
                "normal": (coeff[row["step"] - 1] * 1e6).tolist(),
                "center": by_step.pop((side, row["step"])),
            }
            for row in ledger
            if row["side"] == side and 0 < row["open_min_m2"] <= row["open_max_m2"] < 1
        ]
        for row in result[side]:
            state = row["center"]
            if any(
                state[k] != row[k]
                for k in ("stage", "progress", "contact_min_kn", "contact_max_kn")
            ) or (state["q6_x_m"] is None) != (row["probes"] == 72):
                raise ValueError("unmatched contact record")
    if by_step or [v["step"] for v in result["plus"]] != [
        v["step"] for v in result["minus"]
    ]:
        raise ValueError("unpaired partial states")
    raw = json.dumps(result, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    template = (HERE / "opening-map.html.in").read_text(encoding="utf8")
    if template.count("__OPENINGS__") != 1:
        raise ValueError("wrong template")
    return template.replace("__OPENINGS__", raw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    page = html().encode()
    if options.check:
        if page != options.output.read_bytes():
            raise ValueError("different opening map")
    else:
        with options.output.open("xb") as file:
            file.write(page)
    print(len(page), "bytes")
