"""Balance transverse forces and interpolate the remaining scalar force at fixed load."""

import argparse
from pathlib import Path

import numpy as np
from bridge_axes import read
from bridge_step import run
from compare import require
from force_curve import TRANSVERSE
from force_mixing import Mixer
from force_native_path import measures, search
from force_session import digest


def bracket(rows):
    valid = [(i, item) for i, item in enumerate(rows) if item["status"] == "transverse"]
    pos = [(i, x) for i, x in valid if x["along_kn"] > 0]
    neg = [(i, x) for i, x in valid if x["along_kn"] < 0]
    if not pos or not neg:
        return None
    _, i, j = min(
        (abs(x["factor"] - y["factor"]), i, j) for i, x in pos for j, y in neg
    )
    return i, j


def propose(rows, offsets):
    if not rows:
        return 1.0, None
    pair = bracket(rows)
    if pair:
        i, j = pair
        a, b = rows[i], rows[j]
        t = a["along_kn"] / (a["along_kn"] - b["along_kn"])
        if len(rows) >= 4:
            # Avoid stagnation at one end of a strongly curved branch.
            t = min(0.94, max(0.06, t))
        return a["factor"] + t * (b["factor"] - a["factor"]), (i, j, t)
    signs = [r["along_kn"] for r in rows if r["status"] == "transverse"]
    s = -1 if not signs or signs[0] > 0 else 1
    used = {r["factor"] for r in rows}
    options = [1 + s * d for d in offsets] + [1 - s * d for d in offsets]
    return next((x for x in options if x not in used), None), None


def balance(worker, v, u, offsets):
    base = worker.secant - worker.old
    span = float(v @ base)
    require(0 < abs(span) and np.linalg.norm(base) < 0.009, "invalid secant")
    worker.log(
        {
            "kind": "axes",
            "span_m": span,
            "offsets": offsets,
            "v": digest(v.tobytes()),
            "u": digest(u.tobytes()),
        }
    )
    rows = []
    points = []
    g = worker.gravity
    for i in range(20):
        factor, mix = propose(rows, offsets)
        if factor is None or worker.count > 420:
            break
        if mix is None:
            x = base * factor
        else:
            left, right, t = mix
            x = points[left] + t * (points[right] - points[left])
        worker.log(
            {
                "kind": "start",
                "index": i,
                "factor": factor,
                "mix": mix,
                "step": digest((worker.old + x).tobytes()),
            }
        )
        status, y = search(worker, x, g, v, u, worker.log, accelerate=Mixer())
        if y is None:
            break
        drift = float(v @ (y - base * factor))
        require(abs(drift) < 1e-13, "unexpected amplitude change")
        row, _, r = worker.sample(y, g, 3)
        transverse, along = measures(r, u, row["scale_kn"])
        absolute = worker.old + y
        raw = absolute.astype("<f8").tobytes()
        with (worker.output / f"point-{i}.bin").open("xb") as f:
            f.write(raw)
        item = {
            "kind": "measured",
            "id": row["id"],
            "index": i,
            "factor": factor,
            "status": status,
            "along_kn": along,
            "transverse": transverse,
            "force": row["force"],
            "drift_m": drift,
            "step": digest(raw),
        }
        worker.log(item)
        print(
            round(g * 4096),
            i,
            factor,
            status,
            row["force"],
            along,
            worker.count,
            flush=True,
        )
        rows.append(item)
        points.append(y)
        if status == "transverse" and transverse <= TRANSVERSE and row["force"] <= 1e-8:
            return absolute
        if status != "transverse" and mix is not None:
            break
    worker.log({"kind": "stopped", "samples": worker.count, "tested": len(rows)})
    raise ValueError("no eligible seed; retained the preceding checkpoint")


def advance(lab, root, index, offsets, output=None):
    require(
        4070 <= index <= 4096
        and offsets
        and len(set(offsets)) == len(offsets) <= 8
        and all(0 < x < 0.8 for x in offsets),
        "invalid search range",
    )
    v, u = read(root / "axes")
    return run(
        lab,
        output or root / str(index),
        index,
        root / str(index - 1),
        solver=lambda w: balance(w, v, u, offsets),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "root"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("index", type=int)
    cli.add_argument(
        "--offsets", type=float, nargs="+", default=[0.02, 0.05, 0.10, 0.20]
    )
    cli.add_argument("--output", type=lambda s: Path(s).resolve())
    advance(**vars(cli.parse_args()))
