"""Verify the C-02 frozen-shear replay, then locate force and slip changes."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_correct import HERE, SECOND, TOL
from opening_history import NAMES
from traction_history import arrays, peak, ratio, write
from traction_replay import HASHES, digest


def count(x):
    return int(np.count_nonzero(x))


def distance(a, b):
    return np.linalg.norm((b - a).reshape(len(a), -1), axis=1)


def verify_arrays(info, a, b, bal):
    clock = bal["clock"]
    if (
        clock.shape != (4156, 3)
        or not (clock[:, 2] == 5e-5).all()
        or bal["radius"].min() < 0
        or bal["scale"].min() < 1
    ):
        raise ValueError("invalid clock or error radius")
    np.testing.assert_array_equal(
        clock[:, 0], np.repeat(np.arange(7), [512, 512, 512, 512, 1024, 572, 512])
    )
    anchors = (clock[:, 1] * 64) % 1 == 0
    np.testing.assert_array_equal(clock[anchors, 1], np.tile(np.arange(1, 65) / 64, 7))
    for row in (a, b):
        if (
            row["force"].shape != (4156, 25, 3)
            or row["signed"].shape != (4156, 2)
            or row["counts"].shape != (4156, 4)
            or row["passive"].shape != (448, 72, 2)
            or row["status"].shape != (448, 72)
            or not np.isin(row["status"], [0, 1, 2]).all()
            or not np.all(row["counts"][:, :3].sum(axis=1) == 42560)
            or (row["counts"][:, 3] < 42560).any()
        ):
            raise ValueError("invalid contact history")
    first = int(np.flatnonzero(bal["steps"])[0])
    for key in ("force", "signed", "counts", "discrete"):
        np.testing.assert_array_equal(a[key][:first], b[key][:first])
    for key in ("passive", "status"):
        n = count(anchors[:first])
        np.testing.assert_array_equal(a[key][:n], b[key][:n])
    np.testing.assert_array_equal(bal["frozen"][:first], bal["updated"][:first])
    if not (
        a["discrete"].max() < TOL and a["counts"][:, 3].sum() == info["active_substeps"]
    ):
        raise ValueError("original equilibrium not reproduced")
    np.testing.assert_array_equal(
        [a["counts"][clock[:, 0] == j, :3].sum(axis=0) for j in range(7)],
        info["active_open_stick_slip"],
    )
    return anchors


def evaluate(side, folder):
    root = folder / side
    ref = json.loads((SECOND / side / "audit.json").read_bytes())
    meta = json.loads((root / "summary.json").read_bytes())
    if (
        meta["side"] != side
        or ref["files"] != meta["path"]
        or meta["normal_sha256"] != digest(HERE / "normal-correct.json")
    ):
        raise ValueError("unknown source")
    a, b, bal = [
        arrays(root / f"{k}.npz", meta[k]) for k in ("original", "corrected", "balance")
    ]
    anchors = verify_arrays(ref, a, b, bal)
    clock = bal["clock"]

    def indices(m):
        i = np.flatnonzero(m)
        return int(i[0]) + 1 if len(i) else None

    before, after = (r["force"][:, :, :2] for r in (a, b))
    change = distance(before, after)
    frozen, updated = bal["frozen"], bal["updated"]
    radius = np.sqrt(2.0) * bal["radius"] / bal["scale"]
    # The residual change is exactly the difference of the tangential loads
    # on both faces. Check the two triangle inequalities for its norm.
    extra = np.sqrt(2.0) * change / bal["scale"]
    if np.any(abs(updated - frozen) > extra + 1e-14) or np.any(
        extra > updated + frozen + 1e-14
    ):
        raise ValueError("unbalanced residual change")
    summary = {}
    for j, name in enumerate((*NAMES, "all")):
        mask = (clock[:, 0] == j) if name != "all" else np.ones(len(clock), dtype=bool)
        ix = np.flatnonzero(mask)
        observations = anchors & mask
        at = mask[anchors]
        summary[name] = {
            "steps": len(ix),
            "changed_pressure_centers": count(mask & (bal["steps"] > 0)),
            "first_shear_change": indices(mask & (change > 1e-12)),
            "lasting_shear_changes": count(
                mask & (bal["steps"] == 0) & (change > 1e-12)
            ),
            "peak_shear_change_kn": peak(change, ix),
            "peak_frozen_ratio": peak(frozen, ix),
            "peak_updated_ratio": peak(updated, ix),
            "frozen_over": count(frozen[mask] >= TOL),
            "updated_over": count(updated[mask] >= TOL),
            "updated_over_after_allowance": count((updated - radius)[mask] >= TOL),
            "passive_switches": count(a["status"][at] != b["status"][at]),
            "passive_slip_m": ratio(b["passive"][at], a["passive"][at]),
            "signed_integral_m3": ratio(
                b["signed"][observations], a["signed"][observations]
            ),
        }
    return {
        "source": meta,
        "original_max_ratio": float(a["discrete"].max()),
        "original_partitions": int(a["counts"][:, 3].sum()),
        "corrected_partitions": int(b["counts"][:, 3].sum()),
        "results": summary,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("replay", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = {
        "tolerance": TOL,
        "rebalanced": False,
        "full_history_relative_upper": None,
        "sides": {s: evaluate(s, args.replay) for s in HASHES},
    }
    write(result, args.output, args.check)
    for s, row in result["sides"].items():
        print(s, row["results"]["all"])
