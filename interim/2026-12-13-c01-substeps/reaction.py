"""Separate recontact reaction differences by contact state, node and direction.

Every statistic is based on the same 256 accepted coordinates. The preceding
stage's endpoint is kept separate. Never use a subset to replace the gate.
"""

import argparse
import math
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, observed
from current_audit import replay
from opening import changed, checked, location
from transfer import folder, transfer_case
from uniform import HERE, LEVELS, MESH, read, require, save, sha

START = STAGES.index("recontact") * GRID
STOP = START + GRID
CONTROL = HERE / "transfer.json"
TRIAL = HERE / "opening-comparison.json"


def phases(status):
    require(
        status.ndim == 3 and status.shape[1:] == (GRID + 1, 32) and len(status) > 0,
        "wrong contact layout",
    )
    require(
        np.isin(status, [0, 1, 2]).all() and np.all(status == status[0]),
        "different contact states",
    )
    closed = status[0] != 0
    require(
        not closed[0].any() and closed[-1].all() and np.all(closed[1:] >= closed[:-1]),
        "nonmonotone closure",
    )
    count = closed.sum(axis=1)
    first = int(np.flatnonzero(count)[0])
    last = int(np.flatnonzero(count == 32)[0])
    return {
        "first": first,
        "full": last,
        "contact_counts": count[first : last + 1].tolist(),
    }


def partition(split):
    first, last = split["first"], split["full"]
    require(1 <= first <= last <= GRID, "bad transition")
    return {
        "open": slice(1, first),
        "closing": slice(first, last + 1),
        "closed": slice(last + 1, None),
    }


def pair(delta, split):
    require(
        delta.shape == (GRID + 1, 54, 3) and np.isfinite(delta).all(),
        "invalid reactions",
    )
    energy = delta**2
    by_time = energy.sum(axis=(1, 2))
    by_node = energy[1:].sum(axis=(0, 2))
    by_axis = energy[1:].sum(axis=(0, 1))
    total = float(by_time[1:].sum())
    groups = {
        key: float(by_time[region].sum()) for key, region in partition(split).items()
    }
    require(
        all(
            math.isfinite(x) and math.isclose(x, total, rel_tol=1e-12)
            for x in (sum(groups.values()), by_node.sum(), by_axis.sum())
        ),
        "inconsistent energies",
    )
    return {
        "parent_norm_kn": math.sqrt(by_time[0]),
        "total_kn2": total,
        "phase_kn2": groups,
        "node_kn2": by_node.tolist(),
        "axis_kn2": by_axis.tolist(),
        "grid_kn2": by_time[1:].tolist(),
        "peak_grid": int(np.argmax(by_time[1:])) + 1 if total else None,
        "peak_node": int(np.argmax(by_node)) if total else None,
    }


def evaluate(values, split, archived):
    require(values.shape == (3, GRID + 1, 54, 3), "invalid reaction layout")
    metric = observed(*values[:, 1:])
    require(
        archived["points"] == GRID
        and archived["meets"]
        == (metric["trend"] in ("decreasing_aligned", "identical")),
        "inconsistent archived verdict",
    )
    for k, v in metric.items():
        require(
            math.isclose(archived[k], v, rel_tol=1e-12)
            if isinstance(v, float)
            else archived[k] == v,
            "different stage metric",
        )
    pairs = {
        "coarse": pair(values[0] - values[1], split),
        "fine": pair(values[1] - values[2], split),
    }
    for key, stats in pairs.items():
        require(
            math.isclose(
                math.sqrt(stats["total_kn2"]), metric[key + "_norm"], rel_tol=1e-12
            ),
            "different reaction norm",
        )
    margin = {
        k: pairs["coarse"]["phase_kn2"][k] - pairs["fine"]["phase_kn2"][k]
        for k in partition(split)
    }
    return {"metrics": metric, "pairs": pairs, "coarse_minus_fine_kn2": margin}


def series(work, source, where, case):
    states = []
    forces = []
    for n in LEVELS:
        record = source["levels"][str(n)]
        path = where(work, n)
        require(
            sha(path / "input.json") == record["input_sha256"]
            and read(path / "input.json") == case(n),
            "different input",
        )
        history = replay(path, record)
        states.append(history.grid("contact_status", GRID)[START - 1 : STOP])
        forces.append(history.grid("reaction", GRID)[START - 1 : STOP])
    return np.stack(states), np.stack(forces)


def measure(work):
    checked(work)
    baseline, candidate = read(CONTROL), read(TRIAL)
    require(
        candidate["control_sha256"] == sha(CONTROL)
        and candidate["minimum_divisor"] == 4
        and baseline["mesh_sha256"] == sha(MESH),
        "wrong controls",
    )
    mesh = read(MESH)
    require(mesh["units"] == "m-kN-kPa" and len(mesh["nodes"]) == 54, "wrong mesh")
    s, a = series(work, baseline, folder, transfer_case)
    t, b = series(work, candidate, location, changed)
    split = phases(np.concatenate([s, t]))
    studies = {
        name: evaluate(
            values, split, source["fields"]["reaction"]["by_stage"]["recontact"]
        )
        for name, values, source in [
            ("original", a, baseline),
            ("quarter", b, candidate),
        ]
    }
    return {
        "control_sha256": sha(CONTROL),
        "candidate_sha256": sha(TRIAL),
        "mesh_sha256": sha(MESH),
        "split": split,
        "studies": studies,
        "same_level_changes": {
            str(n): pair(y - x, split) for n, x, y in zip(LEVELS, a, b, strict=True)
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    save(args.out, measure(args.work.resolve()))
