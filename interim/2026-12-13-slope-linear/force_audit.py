"""Compare tangent predictions and independently measured nonlinear residuals."""

import argparse
import gzip
import json
import math
from pathlib import Path

import force_projection as experiment
import late_switch
import numpy as np
from compare import canonical, events, load, require
from experiment import replay
from late_linear import DIM
from partition_audit import POINTS
from recheck_audit import write
from retain_audit import normalized

REF = experiment.REFERENCE
LABELS = ("full", "other", "along", "opposite", "mixed")


def grid():
    yield "start", 0.0, 0.0
    for k in range(17):
        a = 2.0**-k
        yield "full", a, a
        yield "other", a, 0.0
        if k >= 8:
            yield "along", 0.0, a
            yield "opposite", 0.0, -a
    for i in range(4):
        for j in (9, 11, 13, 15):
            for sign in (-1.0, 1.0):
                yield "mixed", 2.0**-i, sign * 2.0**-j


def check_point(data, maximum, total):
    require(len(data) == (9963 * 3 + POINTS) * 8, "partial diagnostic point")
    u = np.frombuffer(data, "<f8", 9963 * 3).reshape(-1, 3)
    n = np.frombuffer(data, "<u8", offset=u.nbytes)
    require(
        np.isfinite(u).all()
        and np.all(u[:, 1] == 0)
        and np.any(u != 0)
        and n.min() >= 1
        and n.max() == maximum
        and n.sum() == total,
        "wrong state or partitions",
    )


def compare_trace(folder, binary):
    with gzip.open(REF / "trial.jsonl.gz") as f:
        previous = [json.loads(raw) for raw in f]
    previous[0].update(binary=binary, mode=experiment.MODE)
    for row in previous[-2:]:
        row["reason"] = "numerical solve failed: force projection complete"
    trace = events(folder / (experiment.MODE + ".jsonl"))
    require(
        canonical(list(map(normalized, trace)))
        == canonical(list(map(normalized, previous)))
        and not (folder / (experiment.MODE + "-fields.json")).exists(),
        "different six-step prefix or accepted diagnostic",
    )
    with gzip.open(REF / "search.jsonl.gz") as f:
        require(
            events(folder / "search.jsonl") == [json.loads(line) for line in f],
            "changed path",
        )
    require(
        (folder / "probes.csv").read_bytes()
        == b"".join((REF / "probes.csv").read_bytes().splitlines(keepends=True)[:2]),
        "changed linear corrections",
    )
    return trace


def analyze(rows, loads, a, b, x, v, u, start):
    require(
        loads.shape == (sum(r["force"] is not None for r in rows), len(b))
        and len(loads) > 0
        and np.array_equal(loads[0], b)
        and np.isfinite(loads).all(),
        "inconsistent force vectors",
    )
    along = v * (v @ x)
    other = x - along
    scale = rows[0]["scale_kn"]
    require(
        math.isfinite(scale) and scale > 0 and rows[0]["force"] == start,
        "initial force",
    )
    linear_error = np.linalg.norm(a @ x - b) / np.linalg.norm(b)
    require(1e-10 < linear_error < 1e-8, "unexpected linear result")
    output = []
    values = iter(loads)
    for i, (r, (name, w, t)) in enumerate(zip(rows, grid(), strict=True)):
        delta = x * w if w == t else other * w + along * t
        require(
            r["id"] == i
            and (r["name"], r["other"], r["along"]) == (name, w, t)
            and r["scale_kn"] == scale
            and type(r["shortage"]) is int
            and 0 <= r["shortage"] <= POINTS
            and type(r["required_max"]) is int
            and r["required_max"] >= 1
            and ((r["shortage"] > 0) == (r["force"] is None))
            and math.isclose(r["norm_m"], np.linalg.norm(delta), rel_tol=1e-12)
            and math.isclose(r["linear_error"], linear_error, rel_tol=0.001),
            "changed candidate",
        )
        predicted = b - a @ delta
        item = dict(r, predicted=float(np.linalg.norm(predicted) / scale))
        if r["force"] is not None:
            residual = next(values)
            require(
                math.isclose(
                    r["force"], np.linalg.norm(residual) / scale, rel_tol=1e-12
                ),
                "wrong measured norm",
            )
            item.update(
                projected_kn=float(u @ residual),
                predicted_projected_kn=float(u @ predicted),
                mismatch=float(np.linalg.norm(residual - predicted) / scale),
            )
        output.append(item)
    return output


def extrema(rows):
    result = {}
    for label in LABELS:
        group = [r for r in rows if r["name"] == label]
        valid = [r for r in group if r["force"] is not None]
        result[label] = {
            "scheduled": len(group),
            "measured": len(valid),
            "best": min(valid, key=lambda r: r["force"], default=None),
        }
    return result


def audit(job, weighted, folder, output, verify):
    late_switch.validate(job)
    prior = load(REF / "summary.json")
    a, b, x, v, u, pair = experiment.basis(weighted)
    along = v * (v @ x)
    build = experiment.check(
        folder, {"load.bin": b, "direction.bin": x, "along.bin": along}
    )
    require(build == load(folder / "build.json"), "different replay")
    trace = compare_trace(folder, build["binary"])
    point = (folder / "point.bin").read_bytes()
    check_point(point, prior["partitions"], prior["corrections"][-1]["outgoing_sum"])
    raw = np.fromfile(folder / "residuals.bin", "<f8").reshape(-1, DIM)
    rows = analyze(events(folder / "samples.jsonl"), raw, a, b, x, v, u, prior["force"])
    stats = {
        "input": prior["input"],
        "parent": prior["parent"],
        "start": prior["start"],
        "target": prior["target"],
        "attempt_accepted": False,
        "point_sha256": replay.sha(folder / "point.bin"),
        "residuals_sha256": replay.sha(folder / "residuals.bin"),
        "system": prior["interventions"][-1]["matrix_rhs_sha256"],
        "pair": pair,
        "norm_along_m": float(np.linalg.norm(along)),
        "norm_other_m": float(np.linalg.norm(x - along)),
        "initial": rows[0],
        "groups": extrema(rows),
    }
    if not verify:
        output.mkdir()
    for file, data in (("summary", stats), ("build", build)):
        write(
            output / (file + ".json"),
            (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    for file, data in (("trial", trace), ("samples", rows)):
        write(
            output / (file + ".jsonl.gz"),
            b"".join(canonical(r) + b"\n" for r in data),
            verify,
        )
    write(output / "point.bin.gz", point, verify)
    for name, group in stats["groups"].items():
        best = group["best"] or {}
        print(
            name,
            group["measured"],
            best.get("other"),
            best.get("along"),
            best.get("force"),
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "weighted", "folder", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.job, args.weighted, args.folder, args.output, args.check)
