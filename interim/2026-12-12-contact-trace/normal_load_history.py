"""Compare P8 normal nodal loads to the original 72-point rule on the saved path."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_load import (
    MASS,
    SHAPE_NORM,
    adaptive_load,
    assemble,
    distance,
    integrate_load,
)
from normal_opening import ALPHA, FACES, ROUND_M
from opening_history import HASHES, NAMES, P8, chain, digest, geometry, replay, table
from pressure_band import read_rows

HERE = Path(__file__).resolve().parent
TARGET = 1e-3
DEPTH = 8


def layout(g, blocks):
    nodes = np.array([b[0][1] for b in blocks])
    if any(b[-1] != 1 for b in blocks) or not np.all(g.system.normal == [0, 0, 1]):
        raise ValueError("unexpected pressure direction")
    ids, indices = np.unique(nodes, return_inverse=True)
    indices = indices.reshape(2, 15)
    xy = g.nodes[ids, :2]
    if len(ids) != 25 or len(np.unique(xy, axis=0)) != 25:
        raise ValueError("wrong node count")
    np.testing.assert_allclose(xy[indices], (ALPHA / 4) @ FACES, rtol=0, atol=1e-14)
    for q, (a, *_) in enumerate(blocks):
        np.testing.assert_allclose(
            g.nodes[a[0], :2], xy[indices[q]], rtol=0, atol=1e-14
        )
        np.testing.assert_allclose(
            g.scalar_c[:, a[0]], -g.scalar_c[:, a[1]], rtol=0, atol=1e-14
        )
    shapes = g.scalar_c[:, ids]
    np.testing.assert_allclose(shapes.sum(axis=1), 1.0, rtol=0, atol=2e-15)
    np.testing.assert_allclose(shapes @ xy, g.positions[:, :2], rtol=0, atol=2e-15)
    return ids, indices, xy, shapes


def enclosure(load, mass, xy, old):
    """Check the total and both first moments against the depth-10 pressure audit."""
    force = np.asarray(
        [float(old["contact_" + side + "_kn"]) for side in ("min", "max")]
    )
    limits = np.array(
        [[float(old[f"{axis}_{s}_m"]) for s in ("min", "max")] for axis in "xy"]
    )
    values = np.r_[load.sum(), load @ xy]
    reference = np.vstack([force, limits * force])
    if np.any(values + mass < reference[:, 0]) or np.any(
        values - mass > reference[:, 1]
    ):
        raise ValueError("force or first moment disagrees with pressure envelope")


def certificate(load, radius):
    size = float(np.linalg.norm(load))
    return radius / (size - radius) if size > radius else None


def history(side, g, prior, *, whole_pad=False):
    hashes, clock, coeff, normal, _, kn = replay(side, g)
    blocks, _ = chain.face.base.prev.geometry(P8 / side)
    ids, indices, xy, shapes = layout(g, blocks)
    # Without clipping, the 6x6 rule is exact for all degree-eight products.
    continuous = (-coeff * 0.5) @ MASS
    signed = np.stack([assemble(x, indices) for x in continuous])
    projected = (-normal * g.area) @ shapes
    np.testing.assert_allclose(signed, projected, rtol=0, atol=ROUND_M)
    sample = (np.maximum(-normal, 0) * g.area) @ shapes
    np.testing.assert_allclose(
        sample.sum(axis=1), np.maximum(-normal, 0) @ g.area, rtol=0, atol=ROUND_M
    )
    rows, payload = [], []
    depths, closed, opened = {}, 0, 0
    largest = 0.0
    uncertain = []
    for i, p in enumerate(-coeff):
        step = i + 1
        selected, rad, depth, estimate = adaptive_load(
            p, indices, target=TARGET, whole_pad=whole_pad
        )
        depths[str(depth)] = depths.get(str(depth), 0) + 1
        if estimate is not None:
            largest = max(largest, estimate)
        if rad and (estimate is None or estimate > TARGET):
            uncertain.append(step)
        prev = prior.get((side, step))
        if prev is None:
            if p.max() < -ROUND_M:
                if rad != 0 or selected.any() or sample[i].any():
                    raise ValueError("traction on an open seam")
                opened += 1
            else:
                if normal[i].max() >= 0 or np.linalg.norm(selected - signed[i]) > rad:
                    raise ValueError("missing partial state")
                closed += 1
            continue
        stage = NAMES[int(clock[i, 0])]
        if prev["stage"] != stage or prev["anchor"] != str((clock[i, 1] * 64) % 1 == 0):
            raise ValueError("different loading path")
        ref, mass = integrate_load(p, DEPTH, whole_pad=whole_pad)
        load = assemble(ref, indices) * kn
        mass *= kn
        radius = mass * SHAPE_NORM
        enclosure(load, mass, xy, prev)
        if np.linalg.norm(load - selected * kn) > radius + rad * kn:
            raise ValueError("adaptive and fixed load estimates do not overlap")
        q = sample[i] * kn
        low, high, rel_low, rel_high = distance(load, q, radius)
        idx = int(np.argmax(abs(load - q)))
        rows.append(
            {
                "side": side,
                "step": step,
                "stage": stage,
                "anchor": prev["anchor"] == "True",
                "depth": depth,
                "adaptive_relative_bound": estimate,
                "reference_relative_bound": certificate(load, radius),
                "norm_kn": float(np.linalg.norm(load)),
                "radius_kn": radius,
                "q6_norm_kn": float(np.linalg.norm(q)),
                "error_min_kn": low,
                "error_max_kn": high,
                "relative_min": rel_low,
                "relative_max": rel_high,
                "node": int(ids[idx]),
                "x_m": float(xy[idx, 0]),
                "y_m": float(xy[idx, 1]),
                "difference_kn": float(q[idx] - load[idx]),
            }
        )
        payload.append([step, load.tolist(), q.tolist()])
    if (closed, opened, len(rows)) != (2929, 1045, 182):
        raise ValueError("incomplete accepted sequence")
    comparable = [r for r in rows if r["relative_min"] is not None]
    metadata = {
        "hashes": hashes,
        "accepted": len(clock),
        "closed": closed,
        "open": opened,
        "partial": len(rows),
        "selected_depths": depths,
        "adaptive_unresolved": uncertain,
        "adaptive_max_defined": largest,
        "q6_relative_defined_partial": len(comparable),
        "q6_outside_target_partial": sum(
            r["relative_min"] > TARGET for r in comparable
        ),
        "q6_zero_partial": sum(r["q6_norm_kn"] == 0 for r in rows),
        "peak_absolute": max(rows, key=lambda r: r["error_min_kn"]),
        "peak_relative": max(comparable, key=lambda r: r["relative_min"]),
        "signed_max_error_kn": float(np.max(abs(signed - projected)) * kn),
        "nodes": ids.tolist(),
        "xy_m": xy.tolist(),
    }
    return metadata, rows, payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--whole-pad",
        action="store_true",
        help="reproduce the original whole-square bound",
    )
    a = parser.parse_args()
    if not __debug__:
        raise RuntimeError("history verification requires assertions")
    items = read_rows("pressure-band.csv")
    prior = {(r["side"], int(r["step"])): r for r in items}
    if len(prior) != 364 or len(items) != 364:
        raise ValueError("wrong partial records")
    g = geometry()
    rows = []
    vectors = {}
    report = {
        "target": TARGET,
        "reference_depth": DEPTH,
        "round_m": ROUND_M,
        "shape_norm": SHAPE_NORM,
        "envelope_sha256": digest(HERE / "pressure-band.csv"),
        "sides": {},
    }
    if not a.whole_pad:
        report["pad_area"] = "compressed_with_strip_accounted_separately"
    for side in HASHES:
        info, partial, data = history(side, g, prior, whole_pad=a.whole_pad)
        report["sides"][side] = info
        rows.extend(partial)
        vectors[side] = data
        print(
            side,
            info["selected_depths"],
            len(info["adaptive_unresolved"]),
            info["adaptive_max_defined"],
            info["q6_outside_target_partial"],
            flush=True,
        )
    files = {
        ".csv": table(rows, all_steps=True),
        ".json": json.dumps(report, indent=2, allow_nan=False) + "\n",
        "-values.json": json.dumps(vectors, separators=(",", ":"), allow_nan=False)
        + "\n",
    }
    destinations = {
        a.prefix.with_name(a.prefix.name + k): v.encode("utf8")
        for k, v in files.items()
    }
    if a.check:
        for path, content in destinations.items():
            if path.read_bytes() != content:
                raise ValueError(f"different output: {path}")
    else:
        if any(p.exists() or p.is_symlink() for p in destinations):
            raise ValueError("use a new prefix")
        for path, content in destinations.items():
            with path.open("xb") as stream:
                stream.write(content)


if __name__ == "__main__":
    main()
