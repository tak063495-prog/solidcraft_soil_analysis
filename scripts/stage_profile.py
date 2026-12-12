"""Sample an undeformed survey line in a completed, checked stage review."""

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path

import numpy as np

if __package__:
    from . import stage_review as review
else:
    import stage_review as review

# Use the same geometry and edge ordering as the section exporter. Rebuild
# the fields from the original frames before using the embedded coordinates.
sys.path.insert(0, str(review.ROOT / "tools"))
from export_stage_section import EDGES, build, geometry, require

SCHEMA = "soil-fem-stage-profile/1"
MANIFEST = "profile.json"
BASES = ("u", "total", "increment")
TOL = 1.0e-10
MAX_SEGMENTS = 4096


def line(start, end, segments):
    a, b = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
    require(a.shape == b.shape == (3,), "expected two 3D points")
    length = math.dist(a, b)
    require(0 < length < math.inf, "expected a finite nonzero survey line")
    require(
        type(segments) is int and 1 <= segments <= MAX_SEGMENTS,
        "invalid interval count",
    )
    points = np.linspace(a, b, segments + 1)
    require(np.all(np.any(np.diff(points, axis=0) != 0, axis=1)), "coincident stations")
    return points, length


def shapes(cell, bary):
    """Build a sparse global-node stencil, removing roundoff on faces."""
    w = np.where(np.abs(bary) <= TOL, 0, bary)
    w /= w.sum()
    if len(cell) == 10:
        w = [*(w * (2 * w - 1)), *(4 * w[i] * w[j] for i, j in EDGES)]
    return {int(k): float(v) for k, v in zip(cell, w, strict=True) if abs(v) > 2e-15}


def locate(mesh, points, region=None):
    """Find all supporting cells. Never interpolate across a split interface."""
    xyz, cells = geometry(mesh)
    ids = np.asarray(mesh["region_ids"])
    require(ids.shape == (len(cells),) and ids.dtype.kind in "iu", "missing region IDs")
    if region is not None:
        require(type(region) is int and np.any(ids == region), "unknown region")
    # Clip the station search per tetrahedron using the dominant axis.
    axis = int(np.argmax(np.abs(points[-1] - points[0])))
    sign = 1 if points[-1, axis] > points[0, axis] else -1
    stations = sign * points[:, axis]
    corners = xyz[cells[:, :4]]
    basis = corners[:, 1:] - corners[:, :1]
    inverse = np.linalg.inv(basis)
    span = np.linalg.norm(basis, axis=2).max(axis=1)
    pad = 4 * TOL * span
    limits = corners[:, :, axis] * sign
    begin = np.searchsorted(stations, limits.min(axis=1) - pad)
    end = np.searchsorted(stations, limits.max(axis=1) + pad, side="right")
    valid = (
        (begin < end)
        & (np.all(corners.min(axis=1) - pad[:, None] <= points.max(axis=0), axis=1))
        & (np.all(corners.max(axis=1) + pad[:, None] >= points.min(axis=0), axis=1))
    )
    if region is not None:
        valid &= ids == region
    choices = [[] for _ in points]
    for idx in np.flatnonzero(valid):
        c = int(idx)
        local = (points[begin[c] : end[c]] - corners[c, 0]) @ inverse[c]
        coords = np.column_stack((1 - local.sum(axis=1), local))
        for k in np.flatnonzero(np.all(coords >= -TOL, axis=1)):
            station = int(begin[c] + k)
            stencil = shapes(cells[c], coords[k])
            hits = choices[station]
            if hits:
                other = hits[0][2]
                # Coincident duplicated nodes on JOINTs can move independently.
                if any(
                    abs(stencil.get(i, 0) - other.get(i, 0)) > 16 * TOL
                    for i in stencil.keys() | other.keys()
                ):
                    regions = sorted({hits[0][1], int(ids[c])})
                    raise ValueError(
                        f"ambiguous station {station}, regions {regions}; specify --region or move the line off the split interface"
                    )
            hits.append((c, int(ids[c]), stencil))
    require(any(choices), "no stations inside selected mesh")
    return choices


def sample(frame, hits):
    for cell, region, stencil in hits:
        field = frame["cells"][cell]
        if field is None:
            continue
        require(field[1] == region, "unmatched active region")
        values = []
        for base in BASES:
            nodes = frame[base]
            for axis in range(3):
                x = math.fsum(f * nodes[k][axis] for k, f in stencil.items())
                require(math.isfinite(x), "non-finite displacement")
                values.append(x)
        return ["active", cell, region, *values]
    return ["inactive" if hits else "outside", None, None, *([None] * 9)]


def profile(mesh, section, *, start, end, segments, region=None):
    points, length = line(start, end, segments)
    choices = locate(mesh, points, region)
    require(
        section["xyz"] == mesh["nodes"]
        and section["cells"] == (mesh.get("tetrahedra10") or mesh["tetrahedra"]),
        "source mesh does not match review",
    )
    frames = []
    for f in section["frames"]:
        require(len(f["cells"]) == len(section["cells"]), "wrong frame size")
        frames.append(
            {"name": f["name"], "rows": [sample(f, hits) for hits in choices]}
        )
    return {
        "schema": SCHEMA,
        "source": section["source"],
        "mesh": section["mesh"],
        "region": region,
        "stations": [
            [float(i / segments * length), *p] for i, p in enumerate(points.tolist())
        ],
        "frames": frames,
    }


def export_data(model):
    # No user-supplied stage or region names in spreadsheet cells.
    table = io.StringIO(newline="")
    writer = csv.writer(table, lineterminator="\n")
    writer.writerow(
        [
            "frame_index",
            "station_index",
            "distance_m",
            "x_m",
            "y_m",
            "z_m",
            "status",
            "element_id",
            "region_id",
            *[
                f"{base}_{axis}_mm"
                for base in ("display", "total", "increment")
                for axis in "xyz"
            ],
        ]
    )
    for i, frame in enumerate(model["frames"]):
        for j, (point, row) in enumerate(
            zip(model["stations"], frame["rows"], strict=True)
        ):
            writer.writerow([i, j, *point, *row])
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    require(template.count("__PROFILE__") == 1, "invalid profile template")
    data = json.dumps(model, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return {
        "profile.csv": table.getvalue().encode(),
        "index.html": template.replace(
            "__PROFILE__", data.replace("<", "\\u003c")
        ).encode(),
    }


def generate(job, output, config=None):
    require(__debug__, "enable assertions when rebuilding a stage review")
    checking = config is None
    if checking:
        saved = review.read(output / MANIFEST)
        require(saved["schema"] == SCHEMA, "unsupported profile manifest")
        config = saved["line"]
    else:
        require(not output.exists(), "use a new output directory")
    proof = review.sha(job / review.MANIFEST)
    review.assemble(job, check=True)
    paths, records, _, _ = review.verified_inputs(job)
    mesh = review.read(job / paths["mesh.json"])
    section = build(mesh, review.read(job / review.RESULT), records[review.RESULT])
    require(
        section == review.payload(job / review.SECTION),
        "section changed from computed fields",
    )
    model = profile(mesh, section, **config)
    files = export_data(model)
    require(
        review.sha(job / review.MANIFEST) == proof
        and review.sha(job / review.RESULT) == section["source"]
        and review.sha(job / paths["mesh.json"]) == records["mesh.json"],
        "source changed during export",
    )
    report = {
        "schema": SCHEMA,
        "line": config,
        "review_sha256": proof,
        "result_sha256": section["source"],
        "files_sha256": {
            name: hashlib.sha256(content).hexdigest() for name, content in files.items()
        },
    }
    if checking:
        require(saved == report, "profile manifest changed")
        for name, content in files.items():
            require((output / name).read_bytes() == content, "profile changed: " + name)
    else:
        files[MANIFEST] = (
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode()
        output.mkdir(parents=True)
        for name in ("profile.csv", MANIFEST, "index.html"):
            with (output / name).open("xb") as f:
                f.write(files[name])
    return len(model["frames"]), len(model["stations"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--start", type=float, nargs=3, metavar=("X", "Y", "Z"))
    cli.add_argument("--end", type=float, nargs=3, metavar=("X", "Y", "Z"))
    cli.add_argument(
        "--segments", type=int, help="number of equal intervals (default 40)"
    )
    cli.add_argument("--region", type=int, help="restrict samples to one region ID")
    cli.add_argument(
        "--check",
        action="store_true",
        help="recreate and compare with saved survey line",
    )
    args = cli.parse_args()
    config = {k: getattr(args, k) for k in ("start", "end", "region", "segments")}
    if args.check:
        if any(v is not None for v in config.values()):
            cli.error("--check reads the saved line without overrides")
        config = None
    else:
        if args.start is None or args.end is None:
            cli.error("specify --start and --end")
        if args.segments is None:
            config["segments"] = 40
    try:
        n, m = generate(args.job, args.output, config)
    except (ValueError, KeyError, OSError, TypeError) as err:
        cli.error(str(err))
    print(
        f"{'Checked' if args.check else 'Exported'} {n} frames, {m} stations: {args.output / 'index.html'}"
    )
