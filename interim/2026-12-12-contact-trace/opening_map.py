"""Build one offline cross-check of the partial opening history with 72 common probes."""

import argparse
import json
from pathlib import Path

from normal_opening import ALPHA
from opening_history import HASHES, geometry, render, replay, table

HERE = Path(__file__).resolve().parent


def html():
    report, ledger = render()
    if report != json.loads((HERE / "opening.json").read_bytes()):
        raise ValueError("changed opening report")
    csv = table(ledger)
    if csv.encode() != (HERE / "opening.csv").read_bytes():
        raise ValueError("changed opening history")
    g = geometry()
    result = {
        "powers": ALPHA.tolist(),
        "points": g.positions[:, :2].tolist(),
        "csv": csv,
    }
    for side in HASHES:
        _, _, coeff, _, _, _ = replay(side, g)
        result[side] = [
            {**row, "normal": (coeff[row["step"] - 1] * 1e6).tolist()}
            for row in ledger
            if row["side"] == side and 0 < row["open_min_m2"] <= row["open_max_m2"] < 1
        ]
    if [v["step"] for v in result["plus"]] != [v["step"] for v in result["minus"]]:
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
