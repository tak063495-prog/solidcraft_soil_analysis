"""Read-only depth variance map. Geometry and displacements stay in the repository."""

import argparse
import json

import numpy as np
from audit_managed import require
from depth_variance import OUTPUT, geometry, layout, read, setup

VIEW = OUTPUT.with_suffix(".html")
TEMPLATE = OUTPUT.with_suffix(".template.html")
CASES = ("one", "reflected", "full")


def catalog():
    result = read(OUTPUT)
    data, _, cells, links, _, _ = setup()
    front = geometry()[0]
    _, weights = layout(front, cells, links)
    nominal = np.rint(np.asarray(front["nodes"]) * 80).astype(int)
    xy = np.rint(np.asarray(data["xz"]) * 80).astype(int)
    values = np.array([result[k]["local_rms_ceil_pm"] for k in CASES]).T
    require(
        values.shape == (1600, 3) and values.dtype.kind in "iu" and values.min() > 0,
        "missing local RMS",
    )
    require(
        result["footprints"] == 1600 and result["area_m2"] == 220, "different domain"
    )
    delta = values[:, 2] - values[:, 0]
    require(
        min(abs(delta)) > 1
        and sum(delta > 0) == result["one_to_full"]["increased"]
        and sum(delta < 0) == result["one_to_full"]["decreased"],
        "ambiguous rounded comparison",
    )
    rows = []
    for face, block, w, v in zip(
        data["faces"], cells.reshape(-1, 3, 10), weights, values, strict=True
    ):
        tri = xy[face]
        sites = nominal[block[:, :4].ravel()][:, [0, 2]]
        require(set(map(tuple, tri)) == set(map(tuple, sites)), "different projection")
        rows.append([*tri.ravel().tolist(), int(w), *v.tolist()])
    return {"rows": rows, "rms": [result[k]["scatter_pm"]["xz"] for k in CASES]}


def render():
    template = TEMPLATE.read_text(encoding="utf8")
    require(template.count("__DATA__") == 1, "unexpected map template")
    return template.replace(
        "__DATA__", json.dumps(catalog(), separators=(",", ":"))
    ).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    raw = render()
    if args.check:
        require(VIEW.read_bytes().replace(b"\r\n", b"\n") == raw, "changed map")
    else:
        with VIEW.open("xb") as f:
            f.write(raw)
