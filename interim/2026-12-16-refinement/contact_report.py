"""Compare complete C-02 paths. No extrapolation to a continuous residual."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from contact import require, source, trace


def read(path, key, side, depth, order):
    with np.load(path.with_suffix(".verified.npz"), allow_pickle=False) as f:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        require(str(f["sha256"]) == digest, "changed after replay")
        check = f["stats"]
        require(
            check.shape == (4156, 3)
            and np.isfinite(check).all()
            and np.all(check.max(axis=0) < [1e-10, 1e-10, 1e-8]),
            "failed replay",
        )
    with np.load(path, allow_pickle=False) as f:
        require(
            str(f["source"]) == key
            and str(f["side"]) == side
            and int(f["depth"]) == depth
            and int(f["order"]) == order
            and int(f["rotate"]) == 0,
            "wrong history",
        )
        return (
            f["u"],
            f["contact"],
            check,
            {
                "sha256": digest,
                "depth": depth,
                "order": order,
                "points": 2 * order**2 * 4**depth,
                "max_residual": float(check[:, 0].max()),
                "max_reassembly_kn": float(check[:, 1].max()),
                "max_yield": float(check[:, 2].max()),
                "worst_increment": int(check[:, 0].argmax() + 1),
                "largest_initial_imbalance": float(f["checks"][:, 2].max()),
            },
        )


def envelope(v):
    return {
        "maximum": float(v.max()),
        "increment": int(v.argmax() + 1),
        "rms": float(np.sqrt(np.mean(v**2))),
    }


def run(root, out, side):
    g, _clock, ids, other, _ix, key, base = source(root, side)
    a, p, s, seven = read(out / ("seven" + side + ".npz"), key, side, 7, 6)
    b, q, t, eight = read(out / ("eight" + side + ".npz"), key, side, 8, 5)
    free = np.isnan(g.constraint)
    rows = []
    metrics = {}
    for name, u, v in (("6_7", base, a), ("6_8", base, b), ("7_8", a, b)):
        delta = u - v
        norm = np.linalg.norm(delta[:, free], axis=1)
        nodes = np.linalg.norm(delta.reshape(len(u), -1, 3), axis=2).max(axis=1) * 1e9
        face = np.linalg.norm(trace(delta, ids, other), axis=2).max(axis=1) * 1e9
        rows.append(nodes)
        metrics[name] = {
            "nodal_nm": envelope(nodes),
            "jump_nm": envelope(face),
            "relative_free_rms": float(
                np.linalg.norm(norm) / np.linalg.norm(v[:, free])
            ),
        }
    loads = np.linalg.norm(p - q, axis=2).max(axis=1)
    data = np.column_stack([*rows, s[:, 0], t[:, 0], loads])
    report = {
        "side": side,
        "source": key,
        "steps": len(a),
        "seven": seven,
        "eight": eight,
        "comparisons": metrics,
        "force_difference_kn": envelope(loads),
    }
    return report, data


def generate(root, out):
    summary = {}
    for side in ("plus", "minus"):
        item, rows = run(root, out, side)
        csv = out / (side + ".csv")
        with csv.open("w", encoding="ascii", newline="\n") as stream:
            np.savetxt(
                stream,
                np.column_stack([np.arange(1, len(rows) + 1), rows]),
                delimiter=",",
                header="increment,d6_d7_nm,d6_d8_nm,d7_d8_nm,d7_residual,d8_residual,d7_d8_nodal_force_kN",
                comments="",
                fmt=["%d"] + ["%.12g"] * 6,
            )
        item["csv_sha256"] = hashlib.sha256(csv.read_bytes()).hexdigest()
        summary[side] = item
        print(side, item["comparisons"], flush=True)
    (out / "contact.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    generate(*map(Path, sys.argv[1:]))
