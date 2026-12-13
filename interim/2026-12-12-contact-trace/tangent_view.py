"""Build a self-contained C-02 browser from the archived fixed and balanced series."""

import argparse
import base64
import json

import numpy as np
from duffy_compare import FOLDERS
from pressure_report import HASHES, HERE, TOL, arrays, digest, load
from tangent_path import SIZES, STEPS

OUTPUT = HERE / "tangent-view.html"


def pack(values):
    if values.shape != (STEPS,) or not np.isfinite(values).all() or np.min(values) < 0:
        raise ValueError("invalid residuals")
    return base64.b64encode(np.asarray(values, dtype="<f8").tobytes()).decode()


def series():
    meta = load(HERE / "tangent-path.json")
    fixed = arrays(HERE / "tangent-path.npz", meta["series_sha256"])
    if meta["threshold"] != TOL:
        raise ValueError("wrong threshold")
    data = {}
    for side in HASHES:
        for rule, count in SIZES.items():
            name = side + "_" + rule
            item = meta["sides"][side]["rules"][rule]["audit"]
            r = fixed[name]
            if (
                item["max_tangent_ratio"] != r.max()
                or item["points"] != count
                or item["over"] != np.sum(r >= TOL)
            ):
                raise ValueError("changed fixed comparison")
            row = {"fixed": pack(r), "points": count}
            if rule in FOLDERS:
                p = HERE / FOLDERS[rule]
                info = load(p / "comparison.json")
                details = info["sides"][side]
                folder = p / side
                b = arrays(folder / "replay.npz", details["audit"]["replay"])["checks"][
                    :, 0
                ]
                if (
                    info["shear_points"] != count
                    or b.max() >= TOL
                    or b.max() != details["all"]["max_replayed"]["value"]
                    or digest(folder / "record.json") != details["audit"]["record"]
                ):
                    raise ValueError("changed balance")
                row["balanced"] = pack(b)
            data[name] = row
    return data


def render(data):
    template = OUTPUT.with_suffix(".html.in").read_bytes()
    if template.count(b"__DATA__") != 1:
        raise ValueError("invalid template")
    return template.replace(
        b"__DATA__", json.dumps(data, separators=(",", ":")).encode()
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    data = render(series())
    if cli.parse_args().check:
        if OUTPUT.read_bytes() != data:
            raise ValueError("different figure")
    else:
        with OUTPUT.open("xb") as f:
            f.write(data)
