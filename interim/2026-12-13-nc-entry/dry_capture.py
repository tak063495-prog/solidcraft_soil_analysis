"""Check the four archived P20 starts, stopping before any material batch is sent."""

import argparse
import ast
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from audit import CONTROLS
from entry import (
    HERE,
    INTERIM,
    P19,
    encode,
    load_parent,
    records,
    require,
    sha,
    target_ids,
)
from observe import observe
from parent_archive import Archive, extract, paths, verify

P2 = INTERIM / "2026-11-25-remaining5-p2/nc_continue.py"
EVAL_SOURCE_SHA = "3324052246094874af8003258c2d9e6aae3cec73946c16c8b9c596259bcf84dc"


class StopBeforeSend(Exception):
    pass


def section(geom, send):
    """Only the pinned Section.evaluate method, with a non-executing sender."""
    src = P2.read_text(encoding="utf8")
    require(sha(src.encode()) == EVAL_SOURCE_SHA, "different P2 section")
    tree = ast.parse(src)
    (cls,) = [
        c for c in tree.body if isinstance(c, ast.ClassDef) and c.name == "Section"
    ]
    (method,) = [
        f for f in cls.body if isinstance(f, ast.FunctionDef) and f.name == "evaluate"
    ]
    env = {"np": np, "json": json, "subprocess": SimpleNamespace(run=send)}
    # Only a hash-pinned method is loaded. The P2 module imports the Unix-only
    # resource module and its main program must not start a continuation.
    exec(compile(ast.Module(body=[method], type_ignores=[]), str(P2), "exec"), env)  # noqa: S102
    labels = list(geom["laws"])
    instance = type("SectionBoundary", (), {"evaluate": env["evaluate"]})()
    instance.base = np.zeros(750)
    instance.b = geom["b"]
    instance.free = geom["free"]
    instance.dofs = geom["dofs"]
    instance.width = 0.001
    instance.binary = None
    instance.laws = list(geom["laws"].values())
    instance.ids = [
        labels.index(geom["materials"][e]) for e in geom["live"] for _ in range(27)
    ]
    return instance


def dry(archive, parent, start):
    calls = []

    def stop(command, *, input, capture_output):
        require(command == [None] and capture_output, "unexpected transport")
        require(
            paths(archive.root, start["total"])[1].is_file(), "missing pre-send receipt"
        )
        calls.append(sha(input))
        raise StopBeforeSend

    m = section(archive.geom, stop)
    state = parent["active_material_states"]
    t = np.asarray(parent["secant"])
    pending = archive.begin(
        start,
        (
            state,
            parent["load"],
            t,
            np.asarray(parent["displacement_m"]),
            parent["next_width"],
        ),
    )
    trial = observe(m, pending)
    counts = np.ones(1296, dtype=int)
    du = (start["width_m"] * t)[:-1]
    require(
        trial.evaluate(state, du, counts) is None and counts.max() == 4 and not calls,
        "expected repartition before first material batch",
    )
    try:
        trial.evaluate(state, du, counts)
    except StopBeforeSend:
        pass
    require(len(calls) == 1 and pending.raw is None, "not stopped at first dispatch")
    return calls[0]


def check(inputs, root, create=False):
    ledger = records()
    missing = target_ids(ledger)
    if create:
        root.mkdir()
    series = [ledger[i][0]["path"] for i in CONTROLS]
    archive = Archive(inputs, root, series, [272, 351])
    controls = []
    reproduced = []
    for total in CONTROLS:
        start, verdict = ledger[total]
        parent = load_parent(P19 / (start["path"] + "-next.json.gz"))
        if create:
            sent = dry(archive, parent, start)
        data, prepared = verify(archive.geom, root, start, verdict)
        require(
            prepared and (not create or sent == data["batch_sha256"]),
            "input not observed",
        )
        require(encode(data["parent"]) == encode(parent), "different saved parent")
        recovered = root / f"extracted-{total}"
        if create:
            extract(recovered, data)
        require(
            encode(load_parent(recovered / "parent.json.gz")) == encode(parent),
            "different extracted state",
        )
        for key, lines in (
            ("entry", data["rows"]),
            ("requests", [r["request"] for r in data["rows"]]),
        ):
            require(
                (recovered / (key + ".jsonl")).read_bytes()
                == b"".join(encode(x) + b"\n" for x in lines),
                "different extracted rows",
            )
        reproduced.extend(data["rows"])
        controls.append(
            {
                "trial": total,
                "series": start["path"],
                "parent_sha256": start["parent_hash"],
                "archive_sha256": sha(encode(data)),
                "batch_sha256": data["batch_sha256"],
                "batch_bytes": data["batch_bytes"],
            }
        )
    require(
        b"".join(encode(x) + b"\n" for x in reproduced)
        == (HERE / "evidence/entry.jsonl").read_bytes(),
        "previous control inputs differ",
    )
    require(all(not paths(root, t)[0].exists() for t in missing), "different archive")
    return {
        "method_sha256": EVAL_SOURCE_SHA,
        "controls": controls,
        "matched_inputs": len(reproduced),
        "absent_stops": missing,
        "global_trials_added": 0,
        "material_batches_sent": 0,
        "recovered_stops": 0,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = check(args.inputs, args.root, not args.check)
    if args.check:
        require(data == json.loads(args.report.read_bytes()), "different summary")
    else:
        with args.report.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    print("Verified", data["matched_inputs"], "input rows. No material batches sent.")
