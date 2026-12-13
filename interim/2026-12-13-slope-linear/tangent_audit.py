"""Check global/local contractions and summarize the constrained slope reversal."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import tangent_build
from compare import canonical, events, load, require
from experiment import replay
from force_lab import PROJECTION
from force_session import point
from recheck_audit import write
from tangent_case import AMPLITUDES, REFERENCE, WIDTHS, check_trace

NAMES = (
    "elastic",
    "shear_face",
    "compression_edge",
    "extension_edge",
    "shear_apex",
    "tension_face",
    "tension_edge",
    "tension_apex",
    "mixed",
)
ENTRY = np.dtype(
    [("path", "<u8"), ("crossed", "<u8"), ("tensor", "<f8", 3), ("direct", "<f8", 3)]
)
POINT = np.dtype(
    [
        ("element", "<u8"),
        ("quadrature", "<u8"),
        ("substeps", "<u8"),
        ("position", "<f8", 3),
        ("volume", "<f8"),
        ("states", ENTRY, 2),
    ]
)


def parse(raw, partitions, size=27):
    require(
        len(raw) == len(partitions) * POINT.itemsize and len(partitions) % size == 0,
        "partial point file",
    )
    data = np.frombuffer(raw, dtype=POINT)
    index = np.arange(len(data))
    require(
        np.array_equal(data["element"], index // size)
        and np.array_equal(data["quadrature"], index % size),
        "point order",
    )
    require(
        np.array_equal(data["substeps"], partitions)
        and np.all((partitions >= 1) & (partitions <= 8)),
        "substep count",
    )
    states = data["states"]
    require(
        np.all(data["volume"] > 0)
        and np.all(states["crossed"] <= 12)
        and all(
            np.isfinite(x).all()
            for x in (
                data["position"],
                data["volume"],
                states["tensor"],
                states["direct"],
            )
        ),
        "invalid contribution",
    )
    code = states["path"].copy()
    for k in range(8):
        digits = code % 10
        require(
            np.all((digits > 0) == (partitions[:, None] > k)), "return history mismatch"
        )
        code //= 10
    require(not code.any(), "return history too long")
    return data


def split(data):
    states = data["states"]
    path = states["path"]
    return {
        "history_changed": path[:, 0] != path[:, 1],
        "last_changed": path[:, 0] % 10 != path[:, 1] % 10,
        "component_crossed": np.any(states["crossed"] > 0, axis=1),
        "subdivided": data["substeps"] > 1,
    }


def contractions(data, summary):
    reference = {r["microns"]: r for r in load(REFERENCE)["curve"]}
    require([s["microns"] for s in summary["states"]] == list(AMPLITUDES), "wrong pair")
    values = []
    for i, endpoint in enumerate(summary["states"]):
        states = data["states"][:, i]
        tensors = list(map(math.fsum, states["tensor"].T))
        direct = list(map(math.fsum, states["direct"].T))
        global_direct = endpoint["differences_kn_m"]
        require(
            endpoint["kn_m"] == reference[AMPLITUDES[i]]["stiffness_kn_m"]
            and max(endpoint["adjoint_error_kn_m"], endpoint["primal_error_kn_m"])
            < 1e-7 * abs(endpoint["kn_m"])
            and abs(tensors[0] - endpoint["kn_m"]) < 1e-9
            and abs(tensors[0] - endpoint["projected_kn_m"]) < 1e-9,
            "local and assembled stiffness differ",
        )
        require(
            len(global_direct) == len(WIDTHS)
            and np.allclose(direct, global_direct, atol=3e-7, rtol=0),
            "directional force mismatch",
        )
        values.append(
            {
                "microns": AMPLITUDES[i],
                "tangent_kn_m": tensors,
                "local_kn_m": direct,
                "global_kn_m": global_direct,
            }
        )
    change = data["states"]["tensor"][:, 1, 0] - data["states"]["tensor"][:, 0, 0]
    require(abs(math.fsum(change) - summary["delta_kn_m"]) < 1e-9, "changed difference")
    return values, change


def analyze(data, summary):
    values, change = contractions(data, summary)
    masks = split(data)

    def subtotal(z):
        return {
            "count": int(z.sum()),
            "sum_kn_m": math.fsum(change[z]),
            "absolute_sum_kn_m": math.fsum(abs(change[z])),
        }

    groups = {name: subtotal(mask) for name, mask in masks.items()}
    groups["history_unchanged"] = subtotal(~masks["history_changed"])
    groups["all"] = subtotal(np.ones(len(data), dtype=bool))
    pairs = data["states"]["path"] % 10
    transitions = {}
    for first, last in np.unique(pairs[masks["last_changed"]], axis=0):
        name = NAMES[first - 1] + "_to_" + NAMES[last - 1]
        transitions[name] = subtotal((pairs[:, 0] == first) & (pairs[:, 1] == last))
    strongest = []
    for p in np.argsort(-abs(change), kind="stable")[:12]:
        row = data[p]
        strongest.append(
            {
                "point": int(p),
                "element": int(row["element"]),
                "quadrature": int(row["quadrature"]),
                "xyz_m": row["position"].tolist(),
                "delta_kn_m": float(change[p]),
                "path": row["states"]["path"].tolist(),
                "crossed": row["states"]["crossed"].tolist(),
            }
        )
    return {
        "strain_steps": [1e-9, 1e-8, 1e-7],
        "direction_steps_m": WIDTHS,
        "contractions": values,
        "groups": groups,
        "transitions": transitions,
        "top": strongest,
    }


def inspect(build, run):
    meta = tangent_build.check(build)
    require(meta == load(build / "build.json"), "changed evaluator")
    summary = load(run / "summary.json")
    require(
        summary["files"]
        == {
            name: replay.sha(run / name)
            for name in ("points.bin", "global.jsonl", "local.jsonl")
        },
        "changed calculation",
    )
    local = events(run / "local.jsonl")
    check_trace(local, meta["binary"])
    log = events(run / "global.jsonl")
    source, start, *records, reject, end = log
    ref = load(REFERENCE)
    require(
        source["parent"] == ref["parent"] == end["state"]
        and source["input"] == ref["input"]
        and start["progress"] == reject["progress"] == ref["target"]
        and end["accepted"] is False
        and end["progress"] == ref["start"]
        and end["reason"]
        == reject["reason"]
        == "numerical solve failed: predictor diagnostics complete"
        and len(records) == 4 + 4 * len(WIDTHS)
        and records[0]["data"] == load(PROJECTION / "summary.json")["system"]
        and all(
            row["kind"] == "response"
            and row["id"] == i
            and row["shortage"] == 0
            and row["tangent"] == (i < 4)
            for i, row in enumerate(records)
        )
        and [s["offset"] for s in summary["states"]]
        == [r["step"] for r in records[2:4]],
        "invalid global trace",
    )
    data = parse(
        (run / "points.bin").read_bytes(),
        np.frombuffer(point(), "<u8", offset=9963 * 24),
    )
    require(abs(math.fsum(data["volume"]) - 220) < 1e-10, "volume")
    report = analyze(data, summary)
    report.update(
        parent=ref["parent"], target=ref["target"], accepted=False, calculation=summary
    )
    return report, data, log, local


def audit(build, run, output, verify):
    report, data, log, local = inspect(build, run)
    if not verify:
        output.mkdir()
    write(
        output / "summary.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    for name, records in (("global", log), ("local", local)):
        write(
            output / (name + ".jsonl.gz"),
            b"".join(canonical(row) + b"\n" for row in records),
            verify,
        )
    print(len(data), report["groups"]["history_changed"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("build", "run", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    audit(args.build, args.run, args.output, args.check)
