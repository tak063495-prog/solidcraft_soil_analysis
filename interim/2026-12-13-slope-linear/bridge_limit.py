"""Measure local equilibrium load under displacement control, without updating material history."""

import argparse
from pathlib import Path

import numpy as np
from bridge_axes import read
from bridge_step import H, diagnostic
from compare import canonical, require
from experiment import ROOT
from force_gravity import load_vector
from force_mixing import Mixer
from force_native_path import measures, search
from force_session import digest


def project(b, target, holding, norm):
    length = float(np.linalg.norm(holding))
    require(length > 0 and norm >= length and target > 0, "invalid gravity vector")
    u = holding / length
    dg = float(u @ b) / length
    g = target + dg
    require(0 < g < 1.1, "outside the local range")
    r = b - dg * holding
    return g, float(np.linalg.norm(r) / max(g * norm, 1))


def guess(points, factors, base, i):
    f = factors[i]
    if len(points) >= 2:
        first, second = points[-2:]
        t = (f - first[0]) / (second[0] - first[0])
        if -1 <= t <= 3:
            return first[1] + t * (second[1] - first[1]), [first[0], second[0], t]
    return base * f, None


def track(w, v, holding, norm, factors):
    g = w.gravity
    length = float(np.linalg.norm(holding))
    u = holding / length
    scale = w.state["scale_kn"]
    require(abs(scale - g * norm) < 1e-10, "not the same load scale")
    base = w.secant - w.old
    span = float(v @ base)
    require(span > 0, "unexpected direction")
    _, _, parent = w.evaluate(w.old.tobytes(), 3)
    initial = float(np.linalg.norm(parent + H * holding) / ((g - H) * norm))
    require(initial <= 1e-8, "inconsistent parent forces")
    w.log(
        {
            "kind": "projection",
            "v": digest(v.tobytes()),
            "holding": digest(holding.tobytes()),
            "norm": norm,
            "length": length,
            "span_m": span,
            "factors": factors,
            "parent_force": initial,
        }
    )
    points = []
    for i, f in enumerate(factors):
        x, mix = guess(points, factors, base, i)
        if np.linalg.norm(x) >= 0.01 or w.count > 400:
            break
        w.log(
            {
                "kind": "start",
                "index": i,
                "factor": f,
                "mix": mix,
                "step": digest((w.old + x).tobytes()),
            }
        )
        status, y = search(w, x, g, v, u, w.log, accelerate=Mixer())
        if y is None:
            raise ValueError("incomplete sample")
        raw = (w.old + y).astype("<f8").tobytes()
        drift = float(v @ (y - f * base))
        require(abs(drift) < 1e-13, "coordinate drift")
        row, _, b = w.evaluate(raw, 3)
        transverse, along = measures(b, u, scale)
        recovered, ratio = project(b, g, holding, norm)
        w.log(
            {
                "kind": "measured",
                "index": i,
                "id": row["id"],
                "factor": f,
                "step": digest(raw),
                "status": status,
                "force": row["force"],
                "transverse": transverse,
                "along_kn": along,
                "drift_m": drift,
                "gravity": recovered,
                "adjusted": ratio,
            }
        )
        with (w.output / f"point-{i}.bin").open("xb") as stream:
            stream.write(raw)
        print(
            i,
            f,
            status,
            round(recovered / H, 9),
            ratio,
            row["force"],
            w.count,
            flush=True,
        )
        if status == "transverse":
            points.append((f, y))
    w.log({"kind": "diagnostic_end", "samples": w.count, "balanced": len(points)})


def run(lab, root, job, layout, output, index, factors):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and not any(output.is_relative_to(p) for p in (lab, job, layout))
        and 4070 <= index <= 4096
        and len(factors) == len(set(factors))
        and all(0 < f <= 8 for f in factors),
        "invalid diagnostic path",
    )
    holding, norm = load_vector(job, layout)
    v, _ = read(root / "axes")
    output.mkdir()
    with (output / "trace.jsonl").open("xb") as stream:

        def log(item):
            stream.write(canonical(item) + b"\n")
            stream.flush()

        with diagnostic(lab, root, index, log, output) as w:
            track(w, v, holding, norm, factors)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("lab", "root", "job", "layout", "output"):
        cli.add_argument(key, type=lambda p: Path(p).resolve())
    cli.add_argument("index", type=int)
    cli.add_argument("factors", type=float, nargs="+")
    run(**vars(cli.parse_args()))
