"""Check fixed-load histories and replay every saved amplitude without Newton updates."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import canonical, events, load, require
from experiment import HERE
from force_amplitude import BASE, GOAL, coordinates, direction, observe, restore, winner
from force_curve import TRANSVERSE
from force_follow import MODE, check
from force_follow_path import verify_step
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION
from force_native_audit import balanced
from force_native_path import MAX_STEPS, axes
from force_native_session import session
from force_near_audit import linear
from force_session import digest
from recheck_audit import write


def inspect_block(rows, mixed):
    start, *steps, last, measured = rows
    nm = start.get("nm")
    step = start["step"]
    status = "transverse" if nm == 0 else None
    updates = attempts = taken = 0
    alpha = previous = None
    mix_allowed = False
    require(len(steps) % 2 == 0, "unpaired event")
    for row, event in zip(steps[::2], steps[1::2]):
        require(status is None and row["id"] == event["id"], "unexpected iterate")
        if event["kind"] == "iterate":
            require(
                row["mode"] == 4
                and row["step"] == step
                and alpha is None
                and event["iteration"] == updates < MAX_STEPS
                and (previous is None or event["transverse"] == previous),
                "wrong point",
            )
            balanced(row, event)
            ratio = event["transverse"]
            if ratio <= TRANSVERSE:
                status = "transverse"
            elif updates + 1 == MAX_STEPS:
                status = "iteration_limit"
            elif event["status"] == "linear_limit":
                checks = event["checks"]
                require(
                    len(checks) == 3
                    and all(
                        (
                            r["upper_1e-18"] > 10**8
                            or r["double_ratio"] > 1e-10
                            or abs(r["amplitude_m"]) > 1e-14
                        )
                        for r in checks
                    ),
                    "incorrect linear failure",
                )
                status = "linear_limit"
            else:
                linear(event["checks"])
                updates += 1
                alpha = 1.0
            require(event["status"] == (status or "correct"), "incorrect stopping test")
            mix_allowed = False
        else:
            require(
                row["mode"] == 3 and 0 <= event["after"] <= row["force"] * (1 + 1e-12),
                "probe",
            )
            if event["kind"] == "line":
                require(
                    alpha is not None and event["alpha"] == alpha >= 2**-7,
                    "step length",
                )
                take = event["after"] < ratio * (1 - 1e-4 * alpha)
                alpha = None if take else alpha * 0.5
                mix_allowed = take and mixed and event["after"] > TRANSVERSE
                if alpha and alpha < 2**-7:
                    status = "no_decrease"
            else:
                require(
                    event["kind"] == "mix" and mix_allowed, "unexpected extra probe"
                )
                take = event["after"] < previous
                attempts += 1
                taken += int(take)
                mix_allowed = False
            require(event["take"] == take, "wrong acceptance")
            if take:
                previous = event["after"]
                step = row["step"]
    require(
        last["id"] == measured["id"]
        and last["mode"] == 3
        and last["step"] == measured["step"] == step
        and last["force"] == measured["force"]
        and (
            (
                nm is None
                and measured["index"] == start["index"]
                and abs(measured["drift_m"]) < 1e-13
            )
            or (
                nm is not None
                and measured["nm"] == nm
                and abs(nm * 1e-9 - measured["offset_m"]) < 1e-13
            )
        )
        and status is not None
        and measured["status"] == status
        and (status == "transverse") == (measured["transverse"] <= TRANSVERSE),
        "invalid endpoint",
    )
    balanced(last, measured)
    return measured | {
        "updates": updates,
        "mix_tried": attempts,
        "mix_taken": taken,
        "initial": start["step"],
    }


def inspect(log, points, binary):
    source, attempt, first, pilot, axis, *body, trial, choice, rejection, end = log
    parent = load(PROJECTION / "summary.json")
    ref = load(HERE / "force-micro" / "summary.json")["axis"]
    require(
        source["mode"] == MODE
        and source["binary"] == binary
        and source["input"] == parent["input"]
        and source["parent"] == parent["parent"] == end["state"]
        and attempt["kind"] == "attempt_started"
        and attempt["progress"] == rejection["progress"] == TARGET
        and first["data"] == parent["system"]
        and pilot["id"] == 1
        and end["accepted"] is False
        and end["progress"] == PARENT
        and end["reason"]
        == rejection["reason"]
        == "numerical solve failed: native diagnostics complete"
        and axis["v"] == ref["v"]
        and axis["u"] == ref["u"],
        "wrong controls",
    )
    prior, _ = coordinates()
    responses = [r for r in log if r["kind"] == "response"]
    require(
        [r["id"] for r in responses] == list(range(len(responses)))
        and trial == responses[-1],
        "changed response order",
    )
    for record, row in zip(prior, responses[2:6], strict=True):
        require(
            verify_step(row, record["base"], record["gravity"]) == record["passed"]
            and row["force"] == record["corrected"]
            and row["strain"] == record["strain"]
            and row["step"] == record["step"],
            "wrong prior",
        )
    require(
        all(
            r["mode"] in (3, 4)
            and r["from"] == BASE
            and r["gravity"] == GOAL
            and r["scale_kn"] == trial["scale_kn"]
            and r["used"] == r["required"] == 129600
            for r in responses[6:-1]
        ),
        "different material history",
    )
    expected = [r for r in responses if r["trial_zero"] is not None]
    notices = [r for r in log if r["kind"] == "newton"]
    for notice, row in zip(notices, expected, strict=True):
        require(
            notice["progress"] == row["gravity"]
            and notice["newton_iteration"] == 0
            and notice["relative_force_residual"] == row["trial_zero"],
            "trial notice",
        )
    rows = [r for r in body if r["kind"] != "newton"][4:]
    out = []
    while rows:
        require(rows[0]["kind"] == "start", "missing start")
        index = next((i for i, it in enumerate(rows) if it["kind"] == "measured"), None)
        require(index is not None, "partial trace")
        record = inspect_block(rows[: index + 1], axis.get("mix", False))
        require(record["step"] == digest(points[record["nm"]]), "changed step")
        out.append(record)
        rows = rows[index + 1 :]
    nm = [r["nm"] for r in out]
    schedule = [0, *axis["shifts"]]
    best = winner(out)
    passed = verify_step(trial, BASE, GOAL)
    require(
        nm == schedule[: len(nm)]
        and len(set(nm)) == len(nm)
        and set(nm) == set(points)
        and (nm == schedule or trial["id"] > 430)
        and out[0]["step"] == prior[-1]["step"]
        and choice
        == {
            "kind": "best",
            "id": trial["id"],
            "nm": best["nm"],
            "passed": passed,
            "complete": nm == schedule,
        }
        and trial["step"] == best["step"]
        and trial["force"] == best["force"],
        "invalid selection",
    )
    return {
        "committed": PARENT,
        "from": BASE,
        "target": GOAL,
        "mixed": axis.get("mix", False),
        "resumed": axis.get("resumed", False),
        "pending": schedule[len(nm) :],
        "points": out,
        "best_nm": best["nm"],
        "passed": passed,
        "strain": trial["strain"],
    }


def replay(lab, seed, curve, points, report, previous):
    trace = []
    with session(lab, trace.append, verify=check, mode=MODE) as worker:
        _, _, v, u = axes(worker, seed, curve)
        left, origin = restore(worker)
        vec = direction(left, origin, v)
        for row in report["points"]:
            nm = row["nm"]
            if report["resumed"] and nm:
                start = next(r for r in previous["points"] if r["nm"] == nm)
                require(
                    start["status"] == "iteration_limit"
                    and start["step"] == row["initial"],
                    "wrong resume",
                )
            else:
                require(
                    digest((origin + nm * 1e-9 * vec).tobytes()) == row["initial"],
                    "wrong initial guess",
                )
            actual = observe(
                worker,
                np.frombuffer(points[nm], "<f8"),
                origin,
                v,
                u,
                nm,
                row["status"],
            )
            require(
                all(row[k] == value for k, value in actual.items() if k != "id"),
                "nonrepeatable measurement",
            )
        result, _, _ = worker.sample(
            np.frombuffer(points[report["best_nm"]], "<f8"), GOAL, 5
        )
        require(
            verify_step(result, BASE, GOAL) == report["passed"]
            and result["strain"] == report["strain"]
            and result["force"] == winner(report["points"])["force"],
            "nonrepeatable result",
        )
    return trace


def audit(lab, seed, curve, folder, output, verify, previous):
    log = events(folder / "amplitude.jsonl")
    points = {
        r["nm"]: (folder / f"shift-{r['nm']}.bin").read_bytes()
        for r in log
        if r["kind"] == "measured"
    }
    report = inspect(log, points, check(lab)["binary"])
    require(report["resumed"] == (previous is not None), "missing previous study")
    repeated = replay(
        lab,
        seed,
        curve,
        points,
        report,
        load(previous / "summary.json") if previous else None,
    )
    if not verify:
        output.mkdir()
    for name, data in (("trace", log), ("replay", repeated)):
        write(
            output / f"{name}.jsonl.gz",
            b"".join(canonical(r) + b"\n" for r in data),
            verify,
        )
    for nm, raw in points.items():
        if nm:
            write(output / f"shift-{nm}.bin.gz", raw, verify)
    write(
        output / "summary.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    print(report["best_nm"], report["passed"], report["pending"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "seed", "curve", "folder", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--check", dest="verify", action="store_true")
    cli.add_argument("--previous", type=Path)
    audit(**vars(cli.parse_args()))
