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


def stations(rows, factors):
    """Continue a prescribed displacement path using its last two equilibrated points."""
    require(
        1 <= len(factors) <= 16
        and len(set(factors)) == len(factors)
        and all(0 < x <= 8 for x in factors),
        "invalid displacement stations",
    )
    n = len(rows)
    if n >= len(factors):
        return None, None
    target = factors[n]
    if n >= 2 and all(r["status"] == "transverse" for r in rows[-2:]):
        left, right = rows[-2]["factor"], rows[-1]["factor"]
        t = (target - left) / (right - left)
        if -1 <= t <= 3:
            return target, (n - 2, n - 1, t)
    return target, None


def propose(rows, offsets, adaptive=False, factors=None):
    pair = bracket(rows)
    if factors is not None and not pair:
        return stations(rows, factors)
    if not rows:
        return 1.0, None
    if pair:
        i, j = pair
        a, b = rows[i], rows[j]
        t = a["along_kn"] / (a["along_kn"] - b["along_kn"])
        if len(rows) >= 4:
            # Avoid stagnation at one end of a strongly curved branch.
            margin = 0.02 if adaptive else 0.06
            t = min(1 - margin, max(margin, t))
        return a["factor"] + t * (b["factor"] - a["factor"]), (i, j, t)
    if adaptive and rows[-1]["status"] == "transverse":
        # A scale estimate from the first four complete increments (kN
        # per unit of secant multiplier). Never use it for acceptance.
        last = rows[-1]
        if len(rows) == 1:
            ratio = last["along_kn"] / 0.0025
            change = min(max(offsets), max(0.002, 1.12 * abs(ratio)))
            return 1.0 - change if ratio > 0 else 1.0 + change, None
        if len(rows) <= 4 and rows[-2]["status"] == "transverse":
            prior = rows[-2]
            delta = last["along_kn"] - prior["along_kn"]
            if abs(last["along_kn"]) < abs(prior["along_kn"]) and delta:
                t = 1.0 + min(1.5, max(0.08, -1.08 * last["along_kn"] / delta))
                value = prior["factor"] + t * (last["factor"] - prior["factor"])
                if abs(value - 1) <= max(offsets) and all(
                    abs(value - r["factor"]) > 1e-8 for r in rows
                ):
                    return value, (len(rows) - 2, len(rows) - 1, t)
    signs = [r["along_kn"] for r in rows if r["status"] == "transverse"]
    s = -1 if not signs or signs[0] > 0 else 1
    used = {r["factor"] for r in rows}
    options = [1 + s * d for d in offsets] + [1 - s * d for d in offsets]
    return next((x for x in options if x not in used), None), None


def balance(worker, v, u, offsets, adaptive=False, factors=None):
    base = worker.secant - worker.old
    span = float(v @ base)
    require(0 < abs(span) and np.linalg.norm(base) < 0.009, "invalid secant")
    worker.log(
        {
            "kind": "axes",
            "span_m": span,
            "offsets": offsets,
            "adaptive": adaptive,
            **({"factors": factors} if factors is not None else {}),
            "v": digest(v.tobytes()),
            "u": digest(u.tobytes()),
        }
    )
    rows = []
    points = []
    g = worker.gravity
    for i in range(20):
        factor, mix = propose(rows, offsets, adaptive, factors)
        if factor is None or worker.count > 420:
            break
        if mix is None:
            x = base * factor
        else:
            left, right, t = mix
            x = points[left] + t * (points[right] - points[left])
        if np.linalg.norm(x) >= 0.01:
            break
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


def advance(lab, root, index, offsets, output=None, adaptive=False, factors=None):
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
        solver=lambda w: balance(w, v, u, offsets, adaptive, factors),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "root"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("index", type=int)
    paths = cli.add_mutually_exclusive_group()
    paths.add_argument(
        "--offsets", type=float, nargs="+", default=[0.02, 0.05, 0.10, 0.20]
    )
    paths.add_argument(
        "--factors",
        type=float,
        nargs="+",
        help="ordered secant multipliers before bracketing",
    )
    cli.add_argument("--output", type=lambda s: Path(s).resolve())
    cli.add_argument("--adaptive", action="store_true")
    advance(**vars(cli.parse_args()))
