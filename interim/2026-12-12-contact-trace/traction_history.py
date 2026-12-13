"""Compare the frozen P8 contact forces and slips with an independent fine rule."""

import argparse
import json
from pathlib import Path

import numpy as np
from opening_history import NAMES
from traction_replay import HASHES, PARTS, RULES, SLIP, WIDTH, balance, digest

POINTS = dict(zip(RULES, (2660, 2660, 72, 1152, 4608, 18432), strict=True))


def arrays(path, expected):
    if digest(path) != expected:
        raise ValueError("changed force cache: " + path.name)
    with np.load(path, allow_pickle=False) as data:
        out = {k: data[k] for k in data.files}
    if not all(np.isfinite(v).all() for v in out.values()):
        raise ValueError("nonfinite force cache")
    return out


def read_side(root, side):
    folder = root / side
    info = json.loads((folder / "summary.json").read_bytes())
    if (
        info["side"] != side
        or tuple(
            info["hashes"][k]
            for k in ("kinematics.npz", "tiles.json", "principal.npz", "slip.npz")
        )
        != (*HASHES[side], SLIP[side])
        or tuple(info["rules"]) != RULES
        or info["active_slip_max_m"] >= 1e-13
        or info["passive_slip_max_m"] >= 1e-13
    ):
        raise ValueError("changed sources")
    bulk = arrays(folder / "bulk.npz", info["bulk_sha256"])
    clock = bulk["clock"]
    if (
        clock.shape != (4156, 3)
        or not np.all(clock[:, 2] == WIDTH)
        or not np.all(bulk["scale"] >= 1.0)
        or not np.all(bulk["fixed"] >= 0.0)
        or bulk["before"].shape != (4156, 2, 25, 3)
    ):
        raise ValueError("unexpected path")
    np.testing.assert_array_equal(
        clock[:, 0], np.repeat(np.arange(7), [512, 512, 512, 512, 1024, 572, 512])
    )
    np.testing.assert_array_equal(
        clock[(clock[:, 1] * 64) % 1 == 0, 1], np.tile(np.arange(1, 65) / 64, 7)
    )
    results = {}
    for name, meta in info["rules"].items():
        row = arrays(folder / (name + ".npz"), meta["sha256"])
        counts = row["counts"]
        if (
            row["force"].shape != (4156, 25, 3)
            or row["signed"].shape != (4156, 2)
            or counts.shape != (4156, 4)
            or counts.dtype.kind != "i"
            or np.min(counts) < 0
            or meta["points"] != POINTS[name]
            or not np.all(counts[:, :3].sum(axis=1) == POINTS[name])
            or np.min(counts[:, 3]) < POINTS[name]
            or counts[:, 3].sum() != meta["partitions"]
        ):
            raise ValueError("unexpected rule")
        row["relative_force"] = balance(
            row["force"], bulk["before"], bulk["fixed"], bulk["scale"]
        )
        results[name] = row
    np.testing.assert_array_equal(
        results["active"]["counts"], results["matched"]["counts"]
    )
    if (
        results["active"]["counts"][:, 3].sum() != PARTS[side]
        or not results["active"]["relative_force"].max()
        == info["active_balance_max"]
        < 1e-10
    ):
        raise ValueError("different equilibrium")
    return info, bulk, results


def peak(values, ix):
    index = int(ix[np.argmax(values[ix])])
    return {"step": index + 1, "value": float(values[index])}


def ratio(trial, ref):
    num = float(np.linalg.norm(trial - ref))
    den = float(np.linalg.norm(ref))
    return {"difference": num, "reference": den, "relative": num / den if den else None}


def segment(trial, ref, ix, observed):
    a, b = trial["force"][ix], ref["force"][ix]
    force = ratio(a[:, :, :2], b[:, :, :2])
    delta = np.linalg.norm((trial["force"] - ref["force"])[:, :, :2], axis=(1, 2))
    return {
        "shear_kn": force,
        "normal_kn": ratio(a[:, :, 2], b[:, :, 2]),
        "peak_shear_difference_kn": peak(delta, ix),
        "peak_relative_force": peak(trial["relative_force"], ix),
        "signed_slip_m3": ratio(trial["signed"][observed], ref["signed"][observed]),
    }


def report(root, side):
    info, bulk, results = read_side(root, side)
    clock = bulk["clock"]
    observed = (clock[:, 1] * 64) % 1 == 0
    stats = {}
    for k in RULES:
        stats[k] = {}
        for j, name in enumerate((*NAMES, "all")):
            mask = (
                clock[:, 0] == j if name != "all" else np.ones(len(clock), dtype=bool)
            )
            stats[k][name] = segment(
                results[k], results["d4"], np.flatnonzero(mask), mask & observed
            )
    return {"source": info, "comparison": stats}


def write(data, path, check):
    content = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if check:
        if path.read_bytes() != content:
            raise ValueError("report changed")
    else:
        with path.open("xb") as f:
            f.write(content)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = {
        "comparison_rule": "d4",
        "rebalanced": False,
        "full_history_relative_upper": None,
        "sides": {side: report(args.root, side) for side in HASHES},
    }
    write(output, args.output, args.check)
