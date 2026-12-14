"""Reconstruct the three physical slices of the accepted Griffiths branch from its free DOFs."""

import argparse
import base64
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from bridge_audit import ARCHIVE, ORIGIN
from bridge_hold import chain
from bridge_hold_record import EVIDENCE, inspect
from bridge_step import checked
from compare import canonical, load, require
from experiment import HERE, ROOT, replay
from force_session import digest
from step_directions import LAYOUT

sys.path.insert(0, str(ROOT / "tools"))
from griffiths_2d import DEPTHS, displacement_metrics, load_reference, sample_nodes
from prepare_slope_h_series import GEOMETRY, slope_mesh

INITIAL = ARCHIVE / "4068-old.bin.gz"
REFERENCE = ROOT / "tests/data/griffiths_2d_reference.json"
HELD = HERE / "full-gravity"
SUMMARY = HERE / "depth-history.json"
TEMPLATE = ROOT / "scripts/trial_slope.html"
LINKS = ("held-nodes.html", "equilibrium.html", "accepted-gravity/index.html")


def geometry(level, ref):
    mesh, _ = slope_mesh(load(GEOMETRY), 2)
    mapping = sample_nodes(mesh, ref)
    for key, item in (("mesh.json", mesh), ("reference-map.json", mapping)):
        require(
            digest(json.dumps(item, indent=2, allow_nan=False).encode())
            == level["files_sha256"][key],
            "changed " + key,
        )
    xyz = np.asarray(mesh["nodes"])
    fixed = [set(mesh["node_sets"][key]) for key in ("fixed_x", "fixed_z")]
    coords = [
        [i, j, 1.0]
        for i in range(len(xyz))
        for j, block in zip((0, 2), fixed, strict=True)
        if i not in block
    ]
    require(digest(canonical(coords)) == LAYOUT, "wrong free component order")
    free = tuple(np.asarray(coords, int)[:, :2].T)
    planes = []
    for depth in DEPTHS:
        ids = np.flatnonzero(xyz[:, 1] == float(depth))
        lookup = {tuple(xyz[i, [0, 2]]): int(i) for i in ids}
        require(len(lookup) == len(ids) == 3321, "duplicate or missing section nodes")
        if not planes:
            positions = list(lookup)
        require(lookup.keys() == set(positions), "unmatched section coordinates")
        planes.append([lookup[key] for key in positions])
    grid = np.array(planes)
    require(
        np.array_equal(np.sort(grid.ravel()), np.arange(len(xyz))), "missing mesh nodes"
    )
    index = {n: i for i, n in enumerate(planes[0])}
    subset = [index[n] for n in mapping[DEPTHS[0]]]
    require(
        np.array_equal(grid[:, subset], [mapping[d] for d in DEPTHS]), "reference order"
    )
    ids = {i: n + 1 for n, i in enumerate(subset)}
    elements = np.asarray(mesh["tetrahedra10"])
    touched = np.bincount(elements.ravel(), minlength=len(xyz))
    vertex = np.isin(grid, elements[:, :4])
    points = []
    for j, (x, z) in enumerate(positions):
        nodes = grid[:, j]
        locks = [[n in block for block in fixed] for n in nodes]
        require(
            locks[1:] == locks[:2] and touched[nodes].min() > 0, "inconsistent support"
        )
        points.append(
            {
                "x": float(x),
                "z": float(z),
                "ref": ids.get(j),
                "nodes": nodes.tolist(),
                "elements": touched[nodes].tolist(),
                "corner": vertex[:, j].tolist(),
                "fixed": locks[0],
            }
        )
    return free, grid, subset, points


def extract_original(source, destination, free, expected):
    require(replay.sha(source) == ORIGIN, "different original run")
    g = load(source)["geostatic"]
    full = np.asarray(g["last_committed"]["displacement_m"])
    raw = full[free].astype("<f8").tobytes()
    check = np.zeros((9963, 3))
    check[free] = checked(raw)
    require(
        np.array_equal(full, check)
        and g["progress"] == 4068 / 4096
        and digest(raw) == expected,
        "incorrect original field",
    )
    with destination.open("xb") as f:
        f.write(gzip.compress(raw, mtime=0))


def summarize(fields, subset, scale):
    # For each (x,z), compare all three depth pairs, including the middle plane.
    pairs = ((0, 1), (0, 2), (1, 2))
    diff = np.stack(
        [np.linalg.norm(fields[:, a] - fields[:, b], axis=-1) for a, b in pairs]
    )
    gap = diff.max(axis=0)
    j = int(gap.argmax())
    return {
        "site": j,
        "pair": list(pairs[int(diff[:, j].argmax())]),
        "gap_mm": float(gap[j] * 1000),
        "ratio": float(gap[j] / scale),
        "reference_max": float(gap[subset].max() / scale),
        "above": int(np.sum(gap > scale * 0.01)),
        "reference_above": int(np.sum(gap[subset] > scale * 0.01)),
    }


def collect():
    receipt = inspect(EVIDENCE, 4096)
    level = load(HELD / "level.json")
    ref = load_reference(REFERENCE)
    require(
        replay.sha(REFERENCE) == level["reference_file_sha256"]
        and receipt["result"] == level["files_sha256"]["result.json"]
        and level["independent_audit_passed"]
        and not level["original_level"]
        and level["elements"] == 4800,
        "unverified held solution",
    )
    scale = float(np.linalg.norm(ref["displacement_xz_m"], axis=1).max())
    free, grid, subset, points = geometry(level, ref)
    rows = []
    values = []

    def record(i, raw, source):
        u = np.zeros((9963, 3))
        u[free] = checked(raw)
        field = u[grid.T][:, :, [0, 2]]
        values.append(field)
        rows.append(
            dict(
                step=i,
                source=source,
                displacement=digest(raw),
                **summarize(field, subset, scale),
            )
        )

    for i, raw, report, log in chain(4096):
        require(log[3]["json"] == LAYOUT, "layout mismatch")
        if i == 4069:
            old = gzip.decompress(INITIAL.read_bytes())
            require(
                digest(old) == log[3]["old"] and log[0]["file"] == ORIGIN,
                "different initial state",
            )
            record(4068, old, ORIGIN)
        record(i, raw, report["sealed"]["file"])
    require(
        len(rows) == 29 and receipt["last_checkpoint"] == rows[-1]["source"],
        "incomplete sequence",
    )
    samples = (HELD / "samples.json.gz").read_bytes()
    require(digest(samples) == level["samples_sha256"], "changed held samples")
    held = json.loads(gzip.decompress(samples))
    require(
        np.array_equal(
            values[-1][subset].transpose(1, 0, 2), [held[d] for d in DEPTHS]
        ),
        "different final displacements",
    )
    scores = displacement_metrics(ref["displacement_xz_m"], held)
    require(all(scores[k] == level[k] for k in scores), "displacement check changed")
    data = np.asarray(values, dtype="<f8").tobytes()
    links = {
        name: digest((HERE / name).read_bytes().replace(b"\r\n", b"\n"))
        for name in LINKS
    }
    meta = {
        "schema": "solidcraft-slope-depth/1",
        "mesh": level["files_sha256"]["mesh.json"],
        "result": receipt["result"],
        "reference": level["reference_file_sha256"],
        "max_m": scale,
        "count": len(points),
        "reference_count": len(subset),
        "depths": [float(d) for d in DEPTHS],
        "scores": scores,
        "steps": rows,
        "field_sha256": digest(data),
        "sites_sha256": digest(canonical(points)),
        "links": links,
        "hotspots": [points[j] for j in sorted({r["site"] for r in rows})],
    }
    return meta, points, data


def render(meta, points, data):
    template = TEMPLATE.read_text(encoding="utf8")
    token = "__HISTORY__"
    require(template.count(token) == 1, "unexpected history template")
    value = canonical(
        {
            "info": meta,
            "points": points,
            "fields": base64.b64encode(data).decode("ascii"),
        }
    )
    require(b"<" not in value, "unsafe data")
    return template.encode().replace(token.encode(), value)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--html", type=Path)
    cli.add_argument(
        "--extract",
        type=Path,
        help="original incomplete.json for recovering the missing initial array",
    )
    cli.add_argument("--save", action="store_true", help="create a new summary only")
    args = cli.parse_args()
    if args.extract:
        free, *_ = geometry(load(HELD / "level.json"), load_reference(REFERENCE))
        _, _, _, events = next(chain(4069))
        extract_original(args.extract, INITIAL, free, events[3]["old"])
    info, sites, fields = collect()
    if args.save:
        with SUMMARY.open("xb") as stream:
            stream.write((json.dumps(info, indent=2, allow_nan=False) + "\n").encode())
    require(info == load(SUMMARY), "changed depth measurements")
    if args.html:
        content = render(info, sites, fields)
        with args.html.open("xb") as stream:
            stream.write(content)
    print(len(info["steps"]), len(sites), info["steps"][-1]["ratio"])
