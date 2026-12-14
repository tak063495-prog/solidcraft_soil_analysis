"""Recompute a contiguous branch without checkpoint stops, then run the unchanged hold stage."""

import argparse
import subprocess
from pathlib import Path

from bridge_audit import ARCHIVE, inspect, read_evidence
from bridge_hold_build import BINARY, check
from bridge_step import H
from compare import canonical, events, load, require
from experiment import ROOT, replay
from force_session import digest


def chain(through):
    require(4069 <= through <= 4096, "invalid gravity range")
    build = load(ARCHIVE / "build.json")
    previous = None
    for i in range(4069, through + 1):
        folder = ARCHIVE / str(i)
        log, raw = read_evidence(folder)
        row = inspect(i, log, raw, previous, build)
        require(row == load(folder / "summary.json"), "different checkpoint evidence")
        yield i, raw, row, log
        previous = row


def verify(trace, through, build):
    irow = 0
    previous = None
    for i, raw, record, log in chain(through):
        if previous is None:
            require(trace[0] == log[0], "different original rejection")
            irow += 1
        old = record["sealed"]
        start, proposal, newton, accepted = trace[irow : irow + 4]
        irow += 4
        require(
            start == log[1] and newton == log[-4] and accepted == log[-3],
            f"different material force or trial at {i}",
        )
        require(
            proposal
            == {
                "kind": "proposal",
                "index": i,
                "predictor": digest(raw),
                "displacement": old["displacement"],
                "parent": record["parent"],
                "prefix": old["prefix"],
                "load": old["load"],
                "release": old["release"],
            }
            and (previous is None or proposal["parent"] == previous["state"]),
            f"changed prediction, parent or force at {i}",
        )
        previous = old
    endpoint = through == 4096
    last = trace[-2] if endpoint else trace[-1]
    hold = trace[irow:-2] if endpoint else trace[irow:-1]
    identity = previous["identity"] | {"solver_binary_sha256": build["binary"]}
    require(
        build["binary"] != previous["identity"]["solver_binary_sha256"]
        and last["kind"] == "recomputed"
        and last["identity"] == identity
        and last["progress"] == previous["gravity"] == through * H
        and last["state"] == previous["state"]
        and last["ledger"] == previous["ledger"]
        and last["strain"] == previous["strain"]
        and last["complete"] == previous["complete"] == endpoint,
        "final state or producer mismatch",
    )
    if endpoint:
        require(
            0 <= last["physical"] <= 1e-8
            and trace[-1]["kind"] == "held"
            and len(trace[-1]["file"]) == 64
            and all(c in "0123456789abcdef" for c in trace[-1]["file"])
            and [r["kind"] for r in hold] == ["attempt_started", "newton", "accepted"]
            and all(
                r["progress"] == 1
                and r["stage_index"] == 1
                and r["stage"] == "retain_full_gravity_state"
                for r in hold
            )
            and hold[-1]["reason"] == "converged_material_force"
            and all(
                r["newton_iteration"] == 0
                and r["relative_force_residual"] == last["physical"]
                for r in hold[1:]
            ),
            "incomplete hold or physical check",
        )
    else:
        require(
            not hold and last["physical"] is None,
            "unexpected hold during prefix replay",
        )
    return {
        "through": through,
        "increments": through - 4068,
        "last_checkpoint": previous["file"],
        "recomputed": last,
        "hold": hold,
        "result": trace[-1]["file"] if endpoint else None,
    }


def run(work, output, through, verify_only):
    build = check(work)
    require(build == load(work / "build.json"), "changed verification executable")
    predictions = output / "predictions"
    trace = output / "trace.jsonl"
    result = output / "result.json"
    if not verify_only:
        require(
            output.is_relative_to((ROOT / "runs").resolve())
            and not output.exists()
            and not output.is_relative_to(work)
            and not (work / "stop").exists(),
            "new output outside the replay build required",
        )
        predictions.mkdir(parents=True)
        for i, raw, _, _ in chain(through):
            with (predictions / f"{i}.bin").open("xb") as stream:
                stream.write(raw)
        with trace.open("xb") as log:
            subprocess.run(
                [work / BINARY, work, str(through)], cwd=output, stdout=log, check=True
            )
    report = verify(events(trace), through, build)
    require(
        check(work) == build
        and (
            (through == 4096 and replay.sha(result) == report["result"])
            or (through != 4096 and not result.exists())
        ),
        "changed inputs or result",
    )
    receipt = report | {"trace": replay.sha(trace)}
    if verify_only:
        require(receipt == load(output / "receipt.json"), "different receipt")
    else:
        with (output / "receipt.json").open("xb") as stream:
            stream.write(canonical(receipt) + b"\n")
    print(
        through, report["increments"], report["recomputed"]["state"], report["result"]
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "output"):
        cli.add_argument(name, type=lambda p: Path(p).resolve())
    cli.add_argument("through", type=int)
    cli.add_argument("--check", dest="verify_only", action="store_true")
    run(**vars(cli.parse_args()))
