"""Audit temporary-state updates and replay the chosen states in a fresh process."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import canonical, events, load, require
from experiment import HERE
from force_chain_report import ORDER
from force_curve import TRANSVERSE
from force_follow import MODE, check
from force_follow_path import saved, verify_step
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION
from force_native_audit import balanced
from force_native_session import session
from force_near_audit import linear
from force_nested import SPAN
from force_session import digest
from late_linear import DIM
from recheck_audit import write


def inspect(log, points, build):
    reference = load(PROJECTION / "summary.json")
    original = load(HERE / "force-micro" / "summary.json")["axis"]
    unchanged = load(HERE / "native-check" / "summary.json")["sequential"]
    source, attempt, initial, pilot, axis, *body, done, rejected, end = log
    require(
        source["binary"] == build["binary"]
        and source["parent"] == end["state"] == reference["parent"]
        and source["mode"] == MODE
        and source["input"] == reference["input"]
        and attempt["kind"] == "attempt_started"
        and attempt["progress"] == rejected["progress"] == TARGET
        and rejected["kind"] == "rejected"
        and end["kind"] == "outcome"
        and end["accepted"] is False
        and end["progress"] == PARENT
        and end["reason"]
        == rejected["reason"]
        == "numerical solve failed: native diagnostics complete"
        and initial["id"] == 0
        and initial["data"] == reference["system"]
        and pilot["id"] == 1
        and axis["v"] == original["v"]
        and axis["u"] == original["u"],
        "wrong parent or controls",
    )
    base = PARENT
    stream = iter(body)
    out = []
    idx = 2
    for d in ORDER:
        head = next(stream)
        g = PARENT + SPAN / d
        require(
            head == {"kind": "stage", "divisor": d, "from": base, "gravity": g},
            "different load sequence",
        )
        start = next(stream)
        step = digest(saved(d).tobytes())
        require(
            start["mode"] == 3
            and start["step"] == step
            and start["gravity"] == g
            and start["from"] == base
            and start["id"] == idx
            and start["used"] == 129600
            and start["force"] > 0,
            "different initial point",
        )
        if len(out) < len(unchanged):
            direct = unchanged[len(out)]
            require(
                direct["divisor"] == d
                and direct["from"] == base
                and direct["corrected"] == start["force"],
                "changed prior path",
            )
        idx += 1
        row = start
        n = 0
        if start["force"] > 1e-8:
            previous = None
            for n in range(32):
                row = next(stream)
                item = next(stream)
                require(
                    row["mode"] == 4
                    and row["id"] == item["id"] == idx
                    and row["step"] == step
                    and row["from"] == base
                    and row["gravity"] == g
                    and row["used"] == 129600
                    and item["kind"] == "iterate"
                    and item["iteration"] == n
                    and (previous is None or previous == item["transverse"]),
                    "different attempted iterate",
                )
                idx += 1
                balanced(row, item)
                if item["transverse"] <= TRANSVERSE:
                    require(item["status"] == "transverse", "missing balance")
                    break
                require(item["status"] == "correct", "missing correction")
                linear(item["checks"])
                for j in range(8):
                    trial = next(stream)
                    line = next(stream)
                    alpha = 2.0**-j
                    require(
                        trial["mode"] == 3
                        and trial["from"] == base
                        and trial["gravity"] == g
                        and line["kind"] == "line"
                        and trial["id"] == line["id"] == idx
                        and line["alpha"] == alpha
                        and 0 <= line["after"] <= trial["force"]
                        and line["take"]
                        == (line["after"] < item["transverse"] * (1 - 1e-4 * alpha)),
                        "line search",
                    )
                    idx += 1
                    if line["take"]:
                        previous = line["after"]
                        step = trial["step"]
                        break
                else:
                    raise ValueError("missing accepted line")
            else:
                raise ValueError("no transverse balance")
        if row["force"] <= 1e-8:
            notice = next(stream)
            require(
                notice["kind"] == "newton"
                and notice["progress"] == g
                and notice["newton_iteration"] == 0
                and notice["relative_force_residual"] == row["force"]
                and notice["maximum_material_partitions"] == 1,
                "missing zero-iteration trial",
            )
        result = next(stream)
        marker = next(stream)
        ok = verify_step(result, base, g)
        require(
            result["id"] == idx
            and result["step"] == step == digest(points[d])
            and result["force"] == row["force"]
            and marker
            == {
                "kind": "final",
                "divisor": d,
                "id": idx,
                "passed": ok,
                "status": "transverse" if start["force"] > 1e-8 else "reused",
            },
            "unverified endpoint",
        )
        change = np.frombuffer(points[d], "<f8") - saved(d)
        out.append(
            {
                "divisor": d,
                "base": base,
                "gravity": g,
                "initial": start["force"],
                "corrected": result["force"],
                "passed": ok,
                "strain": result["strain"],
                "updates": n,
                "step": step,
                "change_m": float(np.linalg.norm(change)),
            }
        )
        idx += 1
        if not ok:
            break
        base = g
    require(
        done["kind"] == "done"
        and done["samples"] == idx
        and done["reason"] == "force"
        and not out[-1]["passed"]
        and next(stream, None) is None
        and set(points) == {p["divisor"] for p in out},
        "changed stop",
    )
    return {"trials": out, "committed": PARENT, "full_gravity": False}


def replay(folder, points, report):
    log = []
    with session(folder, log.append, verify=check, mode=MODE) as worker:
        for row in report["trials"]:
            d = row["divisor"]
            g = row["gravity"]
            start, _, _ = worker.sample(saved(d), g, 3)
            raw = points[d]
            require(
                len(raw) == 8 * DIM and digest(raw) == row["step"],
                "different saved vector",
            )
            result, _, _ = worker.sample(np.frombuffer(raw, "<f8"), g, 5)
            require(
                verify_step(result, row["base"], g) == row["passed"]
                and row["initial"] == start["force"]
                and row["corrected"] == result["force"]
                and row["strain"] == result["strain"],
                "different endpoint force",
            )
    return log


def audit(lab, run, output, verify):
    log = events(run / "follow.jsonl")
    points = {
        a["divisor"]: (run / f"point-{a['divisor']}.bin").read_bytes()
        for a in log
        if a["kind"] == "final"
    }
    report = inspect(log, points, check(lab))
    repeated = replay(lab, points, report)
    if not verify:
        output.mkdir()
    for name, data in (("follow", log), ("replay", repeated)):
        write(
            output / f"{name}.jsonl.gz",
            b"".join(canonical(r) + b"\n" for r in data),
            verify,
        )
    for d, raw in points.items():
        if raw != saved(d).tobytes():
            write(output / f"point-{d}.bin.gz", raw, verify)
    write(
        output / "summary.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    for row in report["trials"]:
        print(
            row["divisor"],
            row["updates"],
            row["initial"],
            row["corrected"],
            row["change_m"],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "run", "output"):
        cli.add_argument(name, type=lambda x: Path(x).resolve())
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.lab, args.run, args.output, args.check)
