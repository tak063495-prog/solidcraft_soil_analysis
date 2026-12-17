"""Use the actual forcing of a verified C-02 endpoint to check its response."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from paired_inverse import HERE, block_data, enclosure

sys.path[:0] = [
    str(HERE.parent / "2026-12-12-contact-trace"),
    str(HERE.parent / "2026-12-16-convergence"),
]
import chain_balance as c
from slip_space import chain_to


def check(row, step, side):
    (center, error), meta, digest = block_data(step, side)
    if (
        row["record"] != meta["record"]
        or row["possible_cells"] != meta["cells"]
        or row["after"]["status"] != "below"
        or row["after"]["upper"] >= 10**8
        or row["transport"]["history_upper"] != row["after"]["history_upper"]
    ):
        raise ValueError("unverified endpoint")
    a = row["load_bounds"]
    first = np.minimum(a["displacement"], np.asarray(a["center"], object) + a["paired"])
    rate, x = enclosure(center, error, first)
    # The scalar maximum of the base displacement is conservative even
    # if it occurs at a different DOF from the largest feedback response.
    g = c.geometry()
    layout = c.sources(g, side)[3:6]
    response = c.Response(*c.compliance(g, layout))
    limit = row["defect_upper"] + max(response.apply(x))
    if limit + row["change_upper"] > c.BOX * c.ATTO:
        raise ValueError("outside the displacement neighborhood")
    return {
        "blocks_sha256": digest,
        "factor_ppb": rate,
        "load": first.tolist(),
        "response": x.tolist(),
        "error_atto": limit,
        "original_error_atto": row["corrected_error_upper"],
        "change_atto": row["change_upper"],
    }


def run():
    step = 872
    hist, head = chain_to(step)
    result = {"step": step, "head": head}
    for side, row in hist[step]["sides"].items():
        item = check(row, step, side)
        result[side] = item
        print(side, item["factor_ppb"], item["error_atto"], item["original_error_atto"])
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    rows = run()
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(rows, f, indent=2, allow_nan=False)
            f.write("\n")
    elif rows != json.loads((HERE / "response.json").read_bytes()):
        raise ValueError("different response")
