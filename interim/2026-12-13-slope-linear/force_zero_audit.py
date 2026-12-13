"""Re-evaluate the saved bracket and test its final predictor on the untouched parent."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import canonical, events, require
from force_amplitude_audit import inspect_block
from force_direct import FACTORS, chord, guess
from force_follow_path import verify_step
from force_gravity import PARENT, TARGET
from force_native_path import axes, measures
from force_native_session import session
from force_session import digest
from force_whole import MODE, check
from force_zero import PAIR, interpolate
from recheck_audit import write


def records(trace, count, points):
    out = []
    starts = [i for i, r in enumerate(trace) if r["kind"] == "start"]
    ends = [i for i, r in enumerate(trace) if r["kind"] == "measured"]
    require(len(ends) == count and len(starts) >= count, "incomplete bracket")
    for i, (a, b) in enumerate(zip(starts[:count], ends, strict=True)):
        item = inspect_block(trace[a : b + 1], True)
        require(
            item["index"] == i
            and item["status"] == "transverse"
            and item["step"] == digest(points[i])
            and all(
                r["from"] == PARENT
                and r["gravity"] == TARGET
                and r["required"] == r["used"] == 129600
                and r["mode"] in (3, 4)
                for r in trace[a : b + 1]
                if r["kind"] == "response"
            ),
            "invalid step",
        )
        out.append(item | {"factor": trace[a].get("factor"), "t": trace[a].get("t")})
    return out


def validate(direct, root, replay, a, b):
    old = records(direct, 3, a)
    chosen = records(root, 4, b)
    require(
        tuple(row["step"] for row in old[:2]) == PAIR
        and tuple(row["factor"] for row in old) == FACTORS,
        "wrong bracket",
    )
    require(all(p["force"] > 1e-8 for p in old + chosen[:-1]), "earlier success")
    source, attempt, initial, pilot, *body, notice, trial, rejected, end = replay
    require(
        source["parent"] == end["state"] == direct[0]["parent"] == root[0]["parent"]
        and source["mode"] == MODE
        and source["settings"]["relative_force_tolerance"] == 1e-8
        and source["settings"]["relative_linear_tolerance"] == 1e-10
        and attempt["progress"] == TARGET
        and initial["data"] == direct[2]["data"]
        and pilot["data"] == root[3]["data"]
        and rejected["kind"] == "rejected"
        and end["accepted"] is False
        and end["progress"] == PARENT,
        "different source",
    )
    for row, item in zip(body, old + chosen, strict=True):
        require(
            row["mode"] == 3
            and row["from"] == PARENT
            and row["gravity"] == TARGET
            and row["force"] == item["force"]
            and row["step"] == item["step"],
            "different replay",
        )
    require(
        verify_step(trial, PARENT, TARGET)
        and trial["step"] == chosen[-1]["step"]
        and trial["force"] == chosen[-1]["force"] == notice["relative_force_residual"]
        and notice["kind"] == "newton"
        and notice["newton_iteration"] == 0
        and notice["progress"] == TARGET
        and notice["maximum_material_partitions"] == 1,
        "missing full native trial",
    )
    return {
        "from": PARENT,
        "target": TARGET,
        "parent": source["parent"],
        "original_job_advanced": False,
        "native_trial": trial,
        "direct": old,
        "interpolated": chosen,
    }


def audit(lab, pilot, curve, history, direct, root, output, verify):
    logs = [events(direct / "direct.jsonl"), events(root / "root.jsonl")]
    points = [
        [(folder / f"point-{i}.bin").read_bytes() for i in range(n)]
        for folder, n in ((direct, 3), (root, 4))
    ]
    rows = [records(t, len(p), p) for t, p in zip(logs, points, strict=True)]
    replay = []
    with session(lab, replay.append, verify=check, mode=MODE) as worker:
        _, _, v, u = axes(worker, pilot, curve)
        ends = []
        for j, group in enumerate(rows):
            for i, item in enumerate(group):
                if j == 0:
                    x = guess(*chord(history), FACTORS[i])
                else:
                    x, t = interpolate(*ends)
                    require(item["t"] == t, "different bracket weight")
                candidate = np.frombuffer(points[j][i], "<f8")
                require(
                    digest(x.tobytes()) == item["initial"]
                    and float(v @ (candidate - x)) == item["drift_m"],
                    "prediction",
                )
                row, _, r = worker.sample(candidate, TARGET, 3)
                require(
                    measures(r, u, row["scale_kn"])
                    == (item["transverse"], item["along_kn"]),
                    "force components",
                )
                if j == 0 and i < 2:
                    ends.append((candidate, item["along_kn"]))
                elif j:
                    ends[int(item["along_kn"] < 0)] = (candidate, item["along_kn"])
        trial, _, _ = worker.sample(candidate, TARGET, 5)
        print("native", trial, flush=True)
    report = validate(*logs, replay, *points)
    if not verify:
        output.mkdir()
    for name, log in zip(("direct", "root", "replay"), [*logs, replay], strict=True):
        write(
            output / f"{name}.jsonl.gz",
            b"".join(canonical(r) + b"\n" for r in log),
            verify,
        )
    for name, group in zip(("direct", "root"), points, strict=True):
        for i, raw in enumerate(group):
            write(output / f"{name}-{i}.bin.gz", raw, verify)
    write(
        output / "summary.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "pilot", "curve", "history", "direct", "root", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--check", dest="verify", action="store_true")
    audit(**vars(cli.parse_args()))
