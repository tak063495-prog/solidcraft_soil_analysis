"""Check the load projection using the serialized force vectors and a new solver process."""

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np
from bridge_audit import ARCHIVE, package, read_evidence
from bridge_axes import read
from bridge_limit import guess, load_vector, project
from bridge_step import LAYOUT, H, checked, diagnostic
from compare import canonical, events, load, require
from experiment import HERE
from force_amplitude_audit import inspect_block
from force_native_path import measures
from force_session import digest
from recheck_audit import write

PROFILE = HERE / "load-4083"
# The guard on the trial displacement stopped the 11th station. Keep the
# unmodified trace, including its incomplete tail, separately from full profiles.
STOPPED_4092 = "ac9ca31ae725b21360a44f42caf57a3110f6a1a67da89d1b82e62e3ce5ebe6d7"


def split(raw, width):
    require(len(raw) % width == 0, "truncated vector")
    return [raw[j : j + width] for j in range(0, len(raw), width)]


def read_profile(folder=None, index=4083):
    folder = folder or HERE / f"load-{index}"

    def raw(filename):
        return gzip.decompress((folder / (filename + ".gz")).read_bytes())

    def rows(name):
        return [json.loads(x) for x in raw(name + ".jsonl").splitlines()]

    width = len(read_evidence(ARCHIVE / str(index - 1))[1])
    return (
        rows("trace"),
        split(raw("points.bin"), width),
        rows("repeat"),
        split(raw("forces.bin"), width),
    )


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15)


def inspect(log, vectors, repeat, forces, index=4083):
    require(4070 <= index <= 4096, "invalid projected increment")
    target = index * H
    first, begin, ready, coords, start, controls, *rows, end = log
    partial = end["kind"] != "diagnostic_end"
    if partial:
        require(
            index == 4092
            and digest(package(log)) == STOPPED_4092
            and end["kind"] == "iterate"
            and end["id"] == 215,
            "unexpected interruption",
        )
        cutoff = max(i for i, row in enumerate(rows) if row["kind"] == "start")
        stopped = rows[cutoff]
        require(stopped["index"] == 10 and stopped["factor"] == 2.5, "different cutoff")
        rows = rows[:cutoff]
    old = load(ARCHIVE / str(index - 1) / "summary.json")
    seal = old["sealed"]
    require(
        first == seal | {"kind": "previous"}
        and begin["kind"] == "attempt_started"
        and ready["kind"] == "ready"
        and ready["parent"] == seal["state"]
        and ready["ledger"] == seal["ledger"]
        and ready["from"] == seal["gravity"] == target - H
        and begin["progress"] == ready["gravity"] == target
        and coords["json"] == LAYOUT
        and coords["old"] == old["predictor"] == start["step"]
        and start["mode"] == 3
        and start["id"] == 0
        and controls["kind"] == "projection"
        and controls["v"] == load(HERE / "force-micro" / "summary.json")["axis"]["v"]
        and repeat[:5] == log[:5],
        "different source",
    )
    require(
        len(forces) == len(vectors) + 2 and len(repeat) == len(vectors) + 5,
        "missing observations",
    )
    hraw, parent, *other = forces
    holding = checked(hraw)
    norm = controls["norm"]
    scale = ready["scale_kn"]
    length = float(np.linalg.norm(holding))
    require(
        digest(hraw) == controls["holding"]
        and close(length, controls["length"])
        and close(norm * target, scale)
        and digest(parent) == start["data"]
        and close(
            float(
                np.linalg.norm(checked(parent) + H * holding) / ((target - H) * norm)
            ),
            controls["parent_force"],
        )
        and controls["parent_force"] <= 1e-8,
        "wrong load or committed state",
    )
    factors = controls["factors"]
    require(
        len(factors) == len(set(factors)) and all(0 < f <= 8 for f in factors),
        "invalid factors",
    )
    path = []
    history = []
    count = 1
    while rows:
        j = len(path)
        start = rows[0]
        stop = next((i for i, r in enumerate(rows) if r["kind"] == "measured"), None)
        require(
            stop is not None and j < len(vectors) and j < len(factors),
            "incomplete profile",
        )
        block = rows[: stop + 1]
        rows = rows[stop + 1 :]
        _, mix = guess(history, factors, 1.0, j)
        require(
            start["kind"] == "start"
            and start["index"] == j
            and start["factor"] == factors[j]
            and start["mix"] == mix,
            "invalid station",
        )
        for r in block[1:-1:2]:
            require(
                r["kind"] == "response"
                and r["id"] == count
                and r["gravity"] == target
                and r["scale_kn"] == scale
                and 1 <= r["required_max"] <= 50000
                and 129600 <= r["used"] <= 129600 * r["required_max"],
                "invalid force sample",
            )
            count += 1
        item = inspect_block(block, True)
        b = checked(other[j])
        g, ratio = project(b, target, holding, norm)
        trans, along = measures(b, holding / length, scale)
        require(
            item["step"] == digest(vectors[j])
            and item["factor"] == factors[j]
            and digest(other[j]) == block[-2]["data"]
            and repeat[5 + j] == block[-2] | {"id": j + 1}
            and close(g, item["gravity"])
            and close(ratio, item["adjusted"])
            and close(along, item["along_kn"])
            and close(trans, item["transverse"])
            and close(float(np.linalg.norm(b) / scale), item["force"]),
            "different projected force",
        )
        if item["status"] == "transverse":
            history.append((item["factor"], 0.0))
            require(ratio <= 1e-8, "unbalanced projection")
        path.append(item)
    require(len(path) == len(vectors), "different sample count")
    if partial:
        require(len(path) == 10 and len(history) == 8, "missing completed stations")
    else:
        require(
            end
            == {"kind": "diagnostic_end", "samples": count, "balanced": len(history)}
            and (len(path) == len(factors) or count > 400),
            "different termination",
        )
    return {
        **(
            {"interrupted_at_factor": stopped["factor"], "last_id": end["id"]}
            if partial
            else {}
        ),
        "parent": seal["file"],
        "target": target,
        "scale_kn": scale,
        "span_m": controls["span_m"],
        "attempts": count,
        "balanced": len(history),
        "points": path,
        "source": digest(package(log)),
    }


def repeat_forces(lab, root, job, layout, log, vectors, index):
    v, _ = read(root / "axes")
    holding, norm = load_vector(job, layout)
    controls = log[5]
    require(norm == controls["norm"], "wrong reference norm")
    replay = []
    forces = [holding.astype("<f8").tobytes()]
    with diagnostic(lab, root, index, replay.append) as w:
        require(replay == log[:4], "parent changed")
        span = float(v @ (w.secant - w.old))
        require(span == controls["span_m"], "wrong projection amplitude")
        for raw, f in zip(
            [w.old.tobytes(), *vectors],
            [0, *controls["factors"][: len(vectors)]],
            strict=True,
        ):
            require(
                abs(float(v @ (checked(raw) - w.old)) - f * span) < 1e-13,
                "wrong secant multiple",
            )
            _, _, b = w.evaluate(raw, 3)
            forces.append(b.astype("<f8").tobytes())
    return replay, forces


def run(lab, root, job, layout, source, output, verify, index):
    output = output or HERE / f"load-{index}"
    if verify:
        log, vectors, redo, forces = read_profile(output, index)
        require(
            inspect(log, vectors, redo, forces, index) == load(output / "summary.json"),
            "changed profile",
        )
    else:
        require(not output.exists(), "fresh archive required")
        log = events(source / "trace.jsonl")
        require(
            log[-1]["kind"] == "diagnostic_end"
            or (index == 4092 and digest(package(log)) == STOPPED_4092),
            "source still running",
        )
        vectors = [
            (source / f"point-{r['index']}.bin").read_bytes()
            for r in log
            if r["kind"] == "measured"
        ]
    redo, forces = repeat_forces(lab, root, job, layout, log, vectors, index)
    result = inspect(log, vectors, redo, forces, index)
    if not verify:
        output.mkdir()
    write(output / "trace.jsonl.gz", package(log), verify)
    write(output / "points.bin.gz", b"".join(vectors), verify)
    write(output / "repeat.jsonl.gz", package(redo), verify)
    write(output / "forces.bin.gz", b"".join(forces), verify)
    write(output / "summary.json", canonical(result) + b"\n", verify)
    print(
        len(vectors),
        result["attempts"],
        result["balanced"],
        max(r["gravity"] / H for r in result["points"] if r["status"] == "transverse"),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("lab", "root", "job", "layout", "source"):
        cli.add_argument(key, type=lambda p: Path(p).resolve())
    cli.add_argument("--index", type=int, default=4083)
    cli.add_argument("--output", type=Path)
    cli.add_argument("--check", dest="verify", action="store_true")
    run(**vars(cli.parse_args()))
