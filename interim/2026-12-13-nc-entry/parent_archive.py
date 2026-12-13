"""Keep a complete immutable NC-01 parent before the first material evaluation."""

import argparse
import gzip
import json
import math
import os
import tempfile
from pathlib import Path

from entry import (
    bind,
    capture,
    encode,
    geometry,
    parent_hash,
    predictor,
    predictor_row,
    records,
    require,
    sha,
)

SCHEMA = "nc01-predictor/1"
STRESS = "effective_stress_compression_positive_kpa"
STRAIN = "plastic_strain_compression_positive"


def publish(file, raw):
    """Only expose a complete file. Existing names, including links, are never replaced."""
    with tempfile.NamedTemporaryFile(dir=file.parent, delete=False) as tmp:
        name = Path(tmp.name)
        try:
            tmp.write(raw)
            tmp.flush()
            os.fsync(tmp.fileno())
        except BaseException:
            tmp.close()
            name.unlink()
            raise
    try:
        os.link(name, file)
    finally:
        name.unlink()


def convert(parent):
    """Freeze the same five quantities as the P20 end-of-series writer."""
    states, load, tangent, displacement, next_width = parent
    data = {
        "active_material_states": states,
        "load": float(load),
        "secant": tangent.tolist(),
        "displacement_m": displacement.tolist(),
        "next_width": float(next_width),
    }
    data["state_hash"] = parent_hash(data)
    return data


def number(x):
    return type(x) in (float, int) and math.isfinite(x)


def vector(row, n):
    return type(row) is list and len(row) == n and all(number(x) for x in row)


def validate(start, parent):
    require(
        start["event"] == "start"
        and type(start["total"]) is int
        and start["total"] > 0
        and type(start["path"]) is str
        and start["path"]
        and "/" not in start["path"],
        "invalid start",
    )
    require(
        number(start["width_m"])
        and start["width_m"] > 0
        and number(start["arc_m"])
        and start["arc_m"] >= 0,
        "invalid trial width or arc",
    )
    bind(start, parent)
    require(
        vector(parent["secant"], 349)
        and vector(parent["displacement_m"], 750)
        and number(parent["load"])
        and number(parent["next_width"])
        and parent["next_width"] > 0,
        "incomplete parent",
    )
    for state in parent["active_material_states"]:
        require(
            vector(state[STRESS], 6)
            and vector(state[STRAIN], 6)
            and type(state["stress_exponent"]) is int
            and number(state["void_ratio"])
            and state["void_ratio"] > 0
            and number(state["preconsolidation_pressure_kpa"])
            and state["preconsolidation_pressure_kpa"] > 0,
            "incomplete material state",
        )


def expected(geom, parent, start, points):
    validate(start, parent)
    require(
        points
        and all(type(p) is int and p in (272, 351) for p in points)
        and len(points) == len(set(points)),
        "invalid selection",
    )
    strain, counts = predictor(geom, parent, start["width_m"])
    rows = [predictor_row(geom, parent, start, i, strain, counts) for i in points]
    labels = list(geom["laws"])
    ids = [labels.index(geom["materials"][e]) for e in geom["live"] for _ in range(27)]
    batch = [
        list(geom["laws"].values()),
        ids,
        parent["active_material_states"],
        strain.tolist(),
        counts.tolist(),
    ]
    raw = json.dumps(batch, allow_nan=False).encode()
    return {
        "schema": SCHEMA,
        "start": start,
        "parent": parent,
        "points": list(points),
        "rows": rows,
        "free_sha256": sha(encode(geom["free"].tolist())),
        "max_partitions": int(counts.max()),
        "batch_sha256": sha(raw),
        "batch_bytes": len(raw),
    }


def paths(root, total):
    require(type(total) is int and total > 0, "invalid trial number")
    base = root / f"trial-{total}"
    return base.with_suffix(".json.gz"), base.with_suffix(".prepared.json")


def receipt(data, raw):
    require(
        isinstance(raw, bytes)
        and len(raw) == data["batch_bytes"]
        and sha(raw) == data["batch_sha256"],
        "unexpected first material batch",
    )
    return {
        "event": "before_material_batch",
        "archive_sha256": sha(encode(data)),
        "batch_sha256": sha(raw),
        "trial": data["start"]["total"],
    }


class Archive:
    """Use begin() before correct(). Record only selected series and point IDs."""

    def __init__(self, inputs, root, series, points):
        self.geom = geometry(inputs)
        self.series = frozenset(series)
        self.points = tuple(points)
        require(
            self.series
            and self.points
            and len(set(self.points)) == len(self.points)
            and all(type(p) is int and p in (272, 351) for p in self.points),
            "invalid selection",
        )
        self.root = root
        root.mkdir(parents=True, exist_ok=True)

    def begin(self, start, parent):
        if start["path"] not in self.series:
            return None
        frozen = convert(parent) if isinstance(parent, tuple) else parent
        data = expected(self.geom, frozen, start, self.points)
        archive, marker = paths(self.root, start["total"])
        require(not marker.exists(), "receipt already exists")
        raw = encode(data)
        publish(archive, gzip.compress(raw, compresslevel=2, mtime=0))
        # Retain the serialized copy so in-place changes cannot alter the expected input.
        return Pending(marker, raw)


class Pending:
    def __init__(self, marker, raw):
        self.marker = marker
        self.raw = raw

    def before_send(self, request_bytes):
        if self.raw is not None:
            evidence = receipt(json.loads(self.raw), request_bytes)
            publish(self.marker, encode(evidence) + b"\n")
            self.raw = None


def verify(geom, root, start, verdict=None):
    archive, marker = paths(root, start["total"])
    raw = gzip.decompress(archive.read_bytes())
    data = json.loads(raw)
    rebuilt = expected(geom, data["parent"], start, data["points"])
    require(encode(rebuilt) == raw, "different predictor or parent")
    prepared = marker.exists()
    if prepared:
        wanted = {
            "event": "before_material_batch",
            "archive_sha256": sha(raw),
            "batch_sha256": data["batch_sha256"],
            "trial": start["total"],
        }
        require(marker.read_bytes() == encode(wanted) + b"\n", "different receipt")
    if verdict is not None:
        require(
            verdict["event"] == "verdict"
            and verdict["path"] == start["path"]
            and verdict["total"] == start["total"],
            "different verdict",
        )
        if verdict["accepted"] is False:
            require(
                verdict["end_hash"] == start["parent_hash"]
                and verdict["lambda_after"] == start["lambda_before"],
                "rejected parent was modified",
            )
        size = data["max_partitions"]
        history = verdict["iterations"]
        if size > 1:
            require(
                history and history[0] == {"repartition": size}, "different partition"
            )
        else:
            require(
                not history or "repartition" not in history[0], "unexpected repartition"
            )
        if size == 4:
            for row in data["rows"]:
                require(
                    encode(
                        capture(
                            geom,
                            data["parent"],
                            start,
                            verdict,
                            row["request"]["point"],
                        )
                    )
                    == encode(row),
                    "different predictor row",
                )
    return data, prepared


def extract(output, data):
    output.mkdir()
    publish(output / "parent.json.gz", gzip.compress(encode(data["parent"]), mtime=0))
    for name, values in (
        ("entry", data["rows"]),
        ("requests", [r["request"] for r in data["rows"]]),
    ):
        publish(output / (name + ".jsonl"), b"".join(encode(r) + b"\n" for r in values))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("trial", type=int)
    cli.add_argument("--extract", type=Path)
    args = cli.parse_args()
    ledger = records()
    if args.trial not in ledger:
        cli.error("unknown P20 trial")
    data, prepared = verify(geometry(args.inputs), args.root, *ledger[args.trial])
    if args.extract:
        extract(args.extract, data)
    print(
        json.dumps(
            {
                "trial": args.trial,
                "parent": data["parent"]["state_hash"],
                "points": data["points"],
                "batch_prepared": prepared,
            }
        )
    )
