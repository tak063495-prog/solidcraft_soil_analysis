"""Validate the triangle-wise upper bounds and build an offline map."""

import argparse
import base64
import json
from pathlib import Path

import numpy as np
from normal_opening import FACES
from normal_rational import CHILDREN
from open_field import HASHES, HERE, PAIRS, SCALE, digest, load, magnitude

ROOT = HERE / "contact-travel"
PAGE = ROOT / "index.html"


def triangles():
    nodes = FACES
    for _ in range(6):
        nodes = ((np.array(CHILDREN) / 2) @ nodes[:, None]).reshape(-1, 3, 2)
    xy = (64 * nodes).astype("i4")
    np.testing.assert_array_equal(xy, 64 * nodes)
    a, b, c = xy.transpose(1, 0, 2)
    x, y = b - a, c - a
    area = x[:, 0] * y[:, 1] - x[:, 1] * y[:, 0]
    if (
        len(xy) != 8192
        or not np.all(abs(area) == 1)
        or np.min(xy) != 0
        or np.max(xy) != 64
    ):
        raise ValueError("invalid subdivision")
    return xy


def encode(values, dtype):
    a = values.astype(dtype)
    np.testing.assert_array_equal(a, values)
    return base64.b64encode(a.tobytes()).decode("ascii")


def payload():
    summary = load(ROOT / "open-field-6.json")
    if (
        summary["cells"] != 8192
        or summary["depth"] != 6
        or summary["full_history_relative_upper"] is not None
    ):
        raise ValueError("incorrect scope")
    reports = {}
    for k, v in summary["inputs"].items():
        path = ROOT / f"travel-{k}-9.json"
        if digest(path) != v:
            raise ValueError("changed reference")
        reports[k] = load(path)
    entries = {}
    with np.load(ROOT / "open-field-6.npz", allow_pickle=False) as arrays:
        for side in HASHES:
            for a, b in PAIRS:
                expected = summary["sides"][side]["pairs"][f"{a}_{b}"]
                refs = reports[str(b)]["sides"][side]["windows"]
                for sample, ref in zip(expected, refs, strict=True):
                    key = f"{side}_{a}_{b}_{ref['first']}"
                    data = arrays[key]
                    if (
                        data.shape != (8192, 2)
                        or data.dtype != np.int64
                        or data.min() < 0
                    ):
                        raise ValueError("incorrect cell values")
                    box = ref["continuous_box"]
                    row = {
                        "first": ref["first"],
                        "last": ref["last"],
                        **magnitude(data, box),
                    }
                    if row != sample:
                        raise ValueError("different bound in map")
                    entries[key] = {"raw": encode(data, "<u4"), **row}
        if set(entries) != set(arrays.files) or len(entries) != 16:
            raise ValueError("missing field")
    return {"fields": entries, "triangles": encode(triangles(), "u1"), "scale": SCALE}


def render():
    source = (HERE / "open_view.template.html").read_text(encoding="utf8")
    if source.count("@@VALUES@@") != 1:
        raise ValueError("missing placeholder")
    raw = json.dumps(payload(), separators=(",", ":"), allow_nan=False)
    return source.replace("@@VALUES@@", raw).encode("utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    args = cli.parse_args()
    content = render()
    if not args.check:
        with args.output.open("xb") as f:
            f.write(content)
    if args.output.read_bytes() != content:
        raise ValueError("different map")
    print("16 maps x 8192 triangles verified")
