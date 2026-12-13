"""Bind accepted predictor vectors, traces and independent replays to a linear checkpoint chain."""

import argparse
import gzip
import json
from pathlib import Path

from bridge_build import ORIGIN, check
from bridge_search import propose
from bridge_step import FIRST, LAYOUT, H, checked, confirm
from compare import canonical, events, load, require
from experiment import HERE, replay
from force_amplitude_audit import inspect_block
from force_session import digest
from late_switch import LAST, REFERENCE
from recheck_audit import write

ARCHIVE = HERE / "accepted-gravity"


def search_trace(body, ready, pred, *, stopped=None):
    require((pred is None) != (stopped is None), "ambiguous exit")
    axes, *rows = body
    ref = load(HERE / "force-micro" / "summary.json")["axis"]
    require(
        axes["kind"] == "axes" and all(axes[k] == ref[k] for k in ("u", "v")),
        "different axes",
    )
    tests = []
    n = 0
    while rows:
        start = rows[0]
        expected, mix = propose(
            tests, axes["offsets"], axes.get("adaptive", False), axes.get("factors")
        )
        require(
            start["kind"] == "start"
            and start["index"] == len(tests)
            and start["factor"] == expected
            and start["mix"] == (list(mix) if mix else None),
            "different prediction",
        )
        end = next((i for i, r in enumerate(rows) if r["kind"] == "measured"), None)
        require(end is not None, "incomplete block")
        for r in rows[1:end:2]:
            require(
                r["kind"] == "response"
                and r["id"] == n
                and r["gravity"] == ready["gravity"]
                and r["scale_kn"] == ready["scale_kn"]
                and 1 <= r["required_max"] <= 50000
                and 129600 <= r["used"] <= 129600 * r["required_max"],
                "wrong sample",
            )
            n += 1
        item = inspect_block(rows[: end + 1], True)
        rows = rows[end + 1 :]
        accepted = item["force"] <= 1e-8 and item["status"] == "transverse"
        require(
            accepted == (not rows and stopped is None) and item["factor"] == expected,
            "wrong stopping criterion",
        )
        tests.append(item)
    if stopped is not None:
        require(
            tests
            and stopped == {"kind": "stopped", "samples": n, "tested": len(tests)},
            "wrong stopped count",
        )
        return tests
    require(
        tests
        and n == pred["id"]
        and tests[-1]["step"] == pred["step"]
        and tests[-1]["force"] == pred["force"],
        "wrong selected displacement",
    )
    return tests


def inspect(index, log, raw, previous, build, repeat=False):
    checked(raw)
    first, begin, ready, coords, *body, pred, notice, accepted, seal = (
        log if repeat else log[:-1]
    )
    require(
        ready["kind"] == "ready"
        and begin["kind"] == "attempt_started"
        and begin["progress"] == ready["gravity"] == index * H
        and coords["kind"] == "coordinates"
        and coords["json"] == LAYOUT
        and pred["kind"] == "predictor"
        and pred["step"] == digest(raw)
        and pred["used"] >= 129600
        and accepted["relative_force_residual"] == pred["force"]
        and accepted["reason"] == "converged_material_force",
        "wrong displacement or load",
    )
    confirm(ready, pred, [notice, accepted, seal], index, build)
    require(
        seal["kind"] == ("replayed" if repeat else "sealed")
        and seal["identity"]
        == REFERENCE["identity"] | {"solver_binary_sha256": build["binary"]},
        "wrong provenance",
    )
    if not repeat:
        require(log[-1] == seal | {"kind": "verified"}, "missing reload")
    if index == 4069:
        failed = first["original_rejection"]
        require(
            previous is None
            and first["kind"] == "origin"
            and first["file"] == ORIGIN
            and first["state"]
            == ready["parent"]
            == load(FIRST / "summary.json")["parent"]
            and first["producer"] == REFERENCE["identity"]["solver_binary_sha256"]
            and first["ledger"] == ready["ledger"]
            and not failed["accepted"]
            and failed["committed_state_unchanged_on_rejection"]
            and failed["reason"] == LAST
            and failed["progress_from"] == 4068 * H
            and failed["progress_to"] == 4069 * H,
            "wrong original rejection",
        )
    else:
        old = previous["sealed"]
        require(
            first == old | {"kind": "previous"}
            and first["state"] == ready["parent"]
            and coords["old"] == previous["predictor"]
            and first["holding"] == seal["holding"]
            and first["ledger"] == ready["ledger"]
            and first["material"] != seal["material"]
            and first["gravity"] == ready["from"]
            and (
                index == 4096 or first["displacement"] == seal["previous_displacement"]
            ),
            "different previous checkpoint",
        )
    if repeat or index == 4069:
        require(not body and pred["id"] == 0, "extra evaluations")
        tests = []
    else:
        tests = search_trace(body, ready, pred)
    return {
        "index": index,
        "parent": ready["parent"],
        "predictor": digest(raw),
        "samples": pred["id"],
        "used": pred["used"],
        "required_max": pred["required_max"],
        "amplitudes": len(tests),
        "corrections": sum(t["updates"] for t in tests),
        "factor": tests[-1]["factor"] if tests else None,
        "sealed": seal,
    }


def package(data):
    return b"".join(canonical(r) + b"\n" for r in data)


def read_evidence(folder):
    data = gzip.decompress((folder / "trace.jsonl.gz").read_bytes())
    vector = gzip.decompress((folder / "absolute.bin.gz").read_bytes())
    return [json.loads(row) for row in data.splitlines()], vector


def audit(lab, root, archive, through, verify):
    require(4069 <= through <= 4096, "invalid endpoint")
    build = check(lab)
    require(build == load(lab / "build.json"), "changed build")
    if not verify:
        archive.mkdir(exist_ok=True)
    write(
        archive / "build.json",
        canonical(build) + b"\n",
        verify or (archive / "build.json").exists(),
    )
    previous = None
    for index in range(4069, through + 1):
        src = root / str(index)
        out = archive / str(index)
        old = verify or out.exists()
        log = events(src / "trace.jsonl")
        raw = (src / "absolute.bin").read_bytes()
        report = inspect(index, log, raw, previous, build)
        receipt = load(src / "receipt.json")
        require(
            receipt
            == {
                "index": index,
                "origin": ORIGIN,
                "solver": build["binary"],
                "parent": report["parent"],
                "previous": previous["sealed"]["file"] if previous else None,
                "predictor": digest(raw),
                "log": digest(package(log)),
                "sealed": report["sealed"],
            }
            and replay.sha(src / "checkpoint.json") == report["sealed"]["file"],
            "wrong receipt",
        )
        if not old:
            out.mkdir()
        write(out / "trace.jsonl.gz", package(log), old)
        write(out / "absolute.bin.gz", raw, old)
        write(
            out / "summary.json",
            (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
            old,
        )
        redo = root / f"verify-{index}"
        if (redo / "receipt.json").exists() or (out / "replay.jsonl.gz").exists():
            repeat = events(redo / "trace.jsonl")
            result = inspect(index, repeat, raw, previous, build, True)
            require(
                result["sealed"] == report["sealed"] | {"kind": "replayed"},
                "different rebuilt run",
            )
            write(
                out / "replay.jsonl.gz",
                package(repeat),
                verify or (out / "replay.jsonl.gz").exists(),
            )
        previous = report
        print(
            index,
            report["amplitudes"],
            report["corrections"],
            report["sealed"]["attempt"]["relative_force_residual"],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lab", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("through", type=int)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--check", dest="verify", action="store_true")
    audit(**vars(cli.parse_args()))
