"""Replay one material batch per genuine P20 control, stopping before global assembly."""

import argparse
import gzip
import json
import subprocess
from pathlib import Path

import numpy as np
from audit import CONTROLS
from build_batch import BINARY, DRIVER, REVISION
from dry_capture import section
from entry import HERE, P19, encode, load_parent, records, require, sha
from observe import observe
from parent_archive import Archive, publish, verify


class BatchReturned(Exception):
    """Local replay boundary. No global residual or correction follows."""


def dispatch(archive, binary, parent, start):
    pending = archive.begin(start, parent)

    class Capture:
        before_send = pending.before_send

        @staticmethod
        def after_send(result):
            pending.after_send(result)
            raise BatchReturned(result)

    model = section(archive.geom, subprocess.run)
    model.binary = str(binary.resolve(strict=True))
    trial = observe(model, Capture())
    counts = np.ones(1296, dtype=int)
    du = (start["width_m"] * np.asarray(parent["secant"]))[:-1]
    args = parent["active_material_states"], du, counts
    require(trial.evaluate(*args) is None and counts.max() == 4, "wrong predictor")
    try:
        trial.evaluate(*args)
    except BatchReturned as stop:
        return stop.args[0]
    raise ValueError("no material result")


def check_output(raw, rows, controls):
    points = json.loads(raw)
    require(len(points) == 1296, "wrong number of results")
    active = 0
    for state, tangent, count in points:
        require(
            isinstance(state, dict)
            and type(state["stress_exponent"]) is int
            and type(count) is int
            and count >= 0
            and len(tangent) == 36
            and np.all(np.isfinite(tangent)),
            "invalid material result",
        )
        active += count > 0
    for row, reference in zip(rows, controls, strict=True):
        idx = row["request"]["point"]
        state, tangent, count = points[idx]
        update = reference["update"]
        target = update["state"] | {"stress_exponent": row["physical_stress_exponent"]}
        require(
            reference["error"] is None
            and count == update["plastic_substeps"]
            and state == target
            and tangent == reference["tangent_column_major"],
            f"different stress, history, tangent or count at {idx}",
        )
    return active


def run(inputs, build, root, output, check):
    binary = build / BINARY
    meta = json.loads((build / "build.json").read_bytes())
    require(
        meta
        == {"source": REVISION, "driver": DRIVER, "binary": sha(binary.read_bytes())},
        "changed executable or source identity",
    )
    ledger = records()
    if not check:
        require(not output.exists(), "use a new summary")
        root.mkdir()
    else:
        require(root.is_dir(), "missing replay")
    archive = Archive(
        inputs,
        root,
        [ledger[t][0]["path"] for t in CONTROLS],
        [272, 351],
        record_response=True,
    )
    controls = [
        json.loads(r)
        for r in (HERE / "evidence/control.jsonl").read_bytes().splitlines()
    ]
    entries = [
        json.loads(r) for r in (HERE / "evidence/entry.jsonl").read_bytes().splitlines()
    ]
    require(len(controls) == len(entries) == 2 * len(CONTROLS), "missing controls")
    reports = []
    for i, t in enumerate(CONTROLS):
        start, verdict = ledger[t]
        parent = load_parent(P19 / (start["path"] + "-next.json.gz"))
        file = root / f"trial-{t}.stdout.gz"
        if not check:
            result = dispatch(archive, binary, parent, start)
            require(
                result.returncode == 0 and result.stderr == b"",
                "material process failed",
            )
            publish(file, gzip.compress(result.stdout, mtime=0))
        raw = gzip.decompress(file.read_bytes())
        result = subprocess.CompletedProcess([binary], 0, raw, b"")
        data, prepared = verify(archive.geom, root, start, verdict, result=result)
        require(
            prepared
            and encode(parent) == encode(data["parent"])
            and data["rows"] == entries[2 * i : 2 * i + 2],
            "changed parent, point or entry",
        )
        active = check_output(raw, data["rows"], controls[2 * i : 2 * i + 2])
        reports.append(
            {
                "trial": t,
                "parent": start["parent_hash"],
                "request": data["batch_sha256"],
                "stdout": sha(raw),
                "bytes": len(raw),
                "points": 1296,
                "plastic_points": active,
                "matched_points": [272, 351],
            }
        )
        print(t, len(raw), active, flush=True)
    require(
        sha(binary.read_bytes()) == meta["binary"],
        "executable changed during comparison",
    )
    summary = {
        "build": meta,
        "global_trials": 0,
        "recovered_stopped_parents": 0,
        "controls": reports,
    }
    text = (json.dumps(summary, allow_nan=False, indent=2) + "\n").encode()
    if check:
        require(output.read_bytes() == text, "changed summary")
    else:
        publish(output, text)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "build", "root", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    run(a.inputs, a.build, a.root, a.output, a.check)
