"""Re-evaluate the displacement stations of a given increment from one accepted parent."""

import argparse
import gzip
import json
from pathlib import Path

from bridge_audit import ARCHIVE, package, read_evidence, search_trace
from bridge_axes import read
from bridge_build import check
from bridge_step import checked, diagnostic
from compare import canonical, events, load, require
from experiment import HERE, replay
from force_native_path import measures
from force_session import digest
from recheck_audit import write

SCAN = HERE / "scan-4082"
PATHS = {
    4082: ("narrow-4082", "wide-4082", "4082"),
    4083: ("narrow-4083", "edgepath-4083", "higher-4083", "centre-4083", "4083"),
    4084: ("narrow-4084", "4084"),
    4092: ("narrow-4092", "fine-4092", "4092"),
    4093: ("narrow-4093", "4093"),
    4095: ("narrow-4095", "far-4095", "4095"),
    4096: ("4096",),
}


def inspect(logs, vectors, repeats, index=4082):
    first, absolute = read_evidence(ARCHIVE / str(index))
    old = load(ARCHIVE / str(index - 1) / "summary.json")
    require(
        logs[-1] == first
        and logs[-1][0] == old["sealed"] | {"kind": "previous"}
        and logs[-1][2]["parent"] == old["sealed"]["state"]
        and repeats[:4] == first[:4],
        "different saved start",
    )
    pos = 0
    scans = []
    for name, log in zip(PATHS[index], logs, strict=True):
        require(
            log[:4] == first[:4] and log[4]["span_m"] == first[4]["span_m"],
            "different restart",
        )
        if name == str(index):
            rows = search_trace(log[4:-5], log[2], log[-5])
        else:
            rows = search_trace(log[4:-1], log[2], None, stopped=log[-1])
        samples = [log[i - 1] for i, row in enumerate(log) if row["kind"] == "measured"]
        for row, response in zip(rows, samples, strict=True):
            raw = vectors[pos]
            checked(raw)
            require(
                digest(raw) == row["step"]
                and repeats[4 + pos] == response | {"id": pos},
                "different re-evaluated force or displacement",
            )
            pos += 1
        scans.append(
            {
                "folder": name,
                "trace": digest(package(log)),
                "points": rows,
                "evaluations": sum(row["kind"] == "response" for row in log),
            }
        )
    require(
        len(vectors) == pos == len(repeats) - 4
        and vectors[-1] == absolute
        and sum(row["force"] <= 1e-8 for scan in scans for row in scan["points"]) == 1,
        "different accepted station",
    )
    return {
        "parent": old["sealed"]["file"],
        "accepted": first[-1]["file"],
        "load": first[2]["load"],
        "gravity": first[2]["gravity"],
        "span_m": first[4]["span_m"],
        "scale_kn": first[2]["scale_kn"],
        "paths": scans,
    }


def read_scan(folder=None, index=4082):
    folder = folder or HERE / f"scan-{index}"

    def trace(key):
        raw = gzip.decompress((folder / (key + ".jsonl.gz")).read_bytes())
        return [json.loads(x) for x in raw.splitlines()]

    logs = [trace(k) for k in PATHS[index][:-1]] + [
        read_evidence(ARCHIVE / str(index))[0]
    ]
    width = len(read_evidence(ARCHIVE / str(index - 1))[1])
    raw = gzip.decompress((folder / "points.bin.gz").read_bytes())
    vectors = [raw[i : i + width] for i in range(0, len(raw), width)]
    return logs, vectors, trace("repeat")


def resample(lab, root, logs, vectors, index):
    parent = root / str(index - 1) / "checkpoint.json"
    v, u = read(root / "axes")
    require(
        check(lab) == load(ARCHIVE / "build.json")
        and replay.sha(parent) == logs[0][0]["file"],
        "changed inputs",
    )
    results = []
    with diagnostic(lab, root, index, results.append) as worker:
        require(results == logs[0][:4], "changed source or load")
        span = float(v @ (worker.secant - worker.old))
        require(span == logs[0][4]["span_m"], "different secant projection")
        stations = [r for log in logs for r in log if r["kind"] == "measured"]
        for raw, t in zip(vectors, stations, strict=True):
            require(digest(raw) == t["step"], "changed displacement")
            amp = float(v @ (checked(raw) - worker.old))
            require(abs(amp - span * t["factor"]) < 1e-13, "different station")
            row, _, force = worker.evaluate(raw, 3)
            tr, along = measures(force, u, row["scale_kn"])
            require(
                tr == t["transverse"] and along == t["along_kn"],
                "different residual",
            )
    return results


def run(lab, root, output, verify, index):
    output = output or HERE / f"scan-{index}"
    if verify:
        logs, vectors, previous = read_scan(output, index)
        require(
            inspect(logs, vectors, previous, index) == load(output / "summary.json"),
            "changed evidence",
        )
    else:
        require(not output.exists(), "new output required")
        logs = [events(root / key / "trace.jsonl") for key in PATHS[index]]
        vectors = []
        for key, log in zip(PATHS[index], logs, strict=True):
            for row in log:
                if row["kind"] == "measured":
                    vectors.append(
                        (root / key / f"point-{row['index']}.bin").read_bytes()
                    )
    repeats = resample(lab, root, logs, vectors, index)
    result = inspect(logs, vectors, repeats, index)
    if not verify:
        output.mkdir()
    for key, log in zip(PATHS[index][:-1], logs[:-1], strict=True):
        write(output / (key + ".jsonl.gz"), package(log), verify)
    write(output / "repeat.jsonl.gz", package(repeats), verify)
    write(output / "points.bin.gz", b"".join(vectors), verify)
    write(output / "summary.json", canonical(result) + b"\n", verify)
    for path in result["paths"]:
        rows = path["points"]
        print(
            path["folder"],
            len(rows),
            path["evaluations"],
            min(r["force"] for r in rows),
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "root"):
        cli.add_argument(name, type=lambda p: Path(p).resolve())
    cli.add_argument("--output", type=Path)
    cli.add_argument("--index", type=int, choices=PATHS, default=4082)
    cli.add_argument("--check", dest="verify", action="store_true")
    run(**vars(cli.parse_args()))
