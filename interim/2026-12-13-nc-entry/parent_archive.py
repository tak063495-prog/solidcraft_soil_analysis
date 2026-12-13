"""Keep a complete immutable NC-01 parent before the first material evaluation."""

import argparse
import gzip
import json
import math
import os
import re
import tempfile
from pathlib import Path

import batch_response
from entry import (
    bind,
    capture_rows,
    check_points,
    encode,
    geometry,
    parent_hash,
    predictor,
    predictor_rows,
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
    strain, counts = predictor(geom, parent, start["width_m"])
    rows = predictor_rows(geom, parent, start, points, strain, counts)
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


def trial_base(root, total):
    require(type(total) is int and total > 0, "invalid trial number")
    return root / f"trial-{total}"


def paths(root, total):
    base = trial_base(root, total)
    return base.with_suffix(".json.gz"), base.with_suffix(".prepared.json")


def response_path(root, total):
    return trial_base(root, total).with_suffix(".response.json")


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

    def __init__(self, inputs, root, series, points, *, record_response=False):
        self.geom = geometry(inputs)
        self.series = frozenset(series)
        self.points = tuple(points)
        require(self.series, "invalid selection")
        check_points(self.points)
        self.root = root
        self.record_response = record_response
        root.mkdir(parents=True, exist_ok=True)

    def begin(self, start, parent):
        if start["path"] not in self.series:
            return None
        frozen = convert(parent) if isinstance(parent, tuple) else parent
        data = expected(self.geom, frozen, start, self.points)
        archive, marker = paths(self.root, start["total"])
        response = response_path(self.root, start["total"])
        require(not marker.exists() and not response.exists(), "receipt already exists")
        raw = encode(data)
        publish(archive, gzip.compress(raw, compresslevel=2, mtime=0))
        # Retain the serialized copy so in-place changes cannot alter the expected input.
        return Pending(marker, raw, response if self.record_response else None)


class Pending:
    def __init__(self, marker, raw, response=None):
        self.marker = marker
        self.raw = raw
        self.response = response

    def before_send(self, request_bytes):
        if self.raw is not None:
            evidence = receipt(json.loads(self.raw), request_bytes)
            publish(self.marker, encode(evidence) + b"\n")
            self.raw = None
            return self.response is not None
        return False

    def after_send(self, result):
        require(self.raw is None and self.response is not None, "unprepared response")
        publish(self.response, batch_response.record(self.marker, result))


def verify(geom, root, start, verdict=None, *, result=None):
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
            actual = capture_rows(geom, data["parent"], start, verdict, data["points"])
            require(encode(actual) == encode(data["rows"]), "different predictor row")
    response = response_path(root, start["total"])
    if response.exists() or result is not None:
        require(response.is_file(), "missing material response")
        info = batch_response.check(response, marker, verdict, result)
        if verdict is not None and info["returncode"] != 0:
            expected_history = [{"repartition": size}] if size > 1 else []
            require(
                verdict["iterations"] == expected_history,
                "not the first material failure",
            )
    return data, prepared


def failed_request(geom, root, start, verdict):
    """Recover a reported active point even when it was not selected at capture."""
    data, _ = verify(geom, root, start, verdict)
    _, marker = paths(root, start["total"])
    response = response_path(root, start["total"])
    require(response.is_file(), "missing material response")
    info = batch_response.check(response, marker, verdict)
    require(info["returncode"] != 0, "first process did not fail")
    failure = re.fullmatch(
        r'Error: "active point (\d+), tangent: [^\r\n]+"\r?\n?', verdict["reason"]
    )
    require(failure is not None, "failure does not identify an active point")
    point = int(failure.group(1))
    check_points([point])
    return expected(geom, data["parent"], start, [point])["rows"][0]


def extract(output, data):
    output.mkdir()
    publish(output / "parent.json.gz", gzip.compress(encode(data["parent"]), mtime=0))
    for name, values in (
        ("entry", data["rows"]),
        ("requests", [r["request"] for r in data["rows"]]),
    ):
        publish(output / (name + ".jsonl"), b"".join(encode(r) + b"\n" for r in values))


def trial_records(ledger, number):
    if ledger is None:
        rows = records().get(number, ())
    else:
        with ledger.open(encoding="utf8") as stream:
            rows = [r for r in map(json.loads, stream) if r.get("total") == number]
    require(
        len(rows) == 2
        and [r.get("event") for r in rows] == ["start", "verdict"]
        and all(type(r["total"]) is int and r["total"] == number for r in rows),
        "expected one start and one verdict in order",
    )
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("trial", type=int)
    cli.add_argument(
        "--ledger", type=Path, help="separate experiment in P20 JSONL format"
    )
    cli.add_argument("--extract", type=Path)
    cli.add_argument(
        "--failed-request",
        type=Path,
        help="write the first failing point as one request JSONL row",
    )
    args = cli.parse_args()
    rows = trial_records(args.ledger, args.trial)
    geom = geometry(args.inputs)
    data, prepared = verify(geom, args.root, *rows)
    if args.failed_request:
        row = failed_request(geom, args.root, *rows)
        publish(args.failed_request, encode(row["request"]) + b"\n")
    if args.extract:
        extract(args.extract, data)
    print(
        json.dumps(
            {
                "trial": args.trial,
                "parent": data["parent"]["state_hash"],
                "points": data["points"],
                "batch_prepared": prepared,
                "response_recorded": response_path(args.root, args.trial).is_file(),
                "ledger": "separate" if args.ledger else "P20",
            }
        )
    )
