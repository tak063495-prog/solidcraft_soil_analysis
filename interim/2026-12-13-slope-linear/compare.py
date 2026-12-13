"""Check a matched pair of sparse solver experiments against the held-out parent."""

import argparse
import hashlib
import json
import math
import os
import re
from pathlib import Path

from experiment import BEFORE, OPTION, PREVIOUS, REFERENCE, ROOT, replay, sources

KINDS = ("ilu0", "ilut")
VERSIONS = ("old", "new")
BASE_MANIFEST = "bb0e38e2af70f144f3d58721c00f737c83c88cf9b9dfdb8b911bbcaee0bd589b"


def require(value, message):
    if not value:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_bytes())


def events(path):
    data = path.read_bytes()
    require(data.endswith(b"\n"), "truncated trace")
    return [json.loads(row) for row in data.splitlines()]


def canonical(value):
    return json.dumps(
        value, sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()


def check(rows, kind, exe, *, ilut=OPTION, baseline=None):
    source = rows[0]
    previous = events(PREVIOUS / "trial/h9.jsonl") if baseline is None else baseline
    control = json.loads(canonical(previous[0]))
    control["binary"] = exe
    if kind == "ilut":
        control["settings"]["linear_solver"]["options"]["ilut"] = ilut
    require(
        kind in KINDS and canonical(source) == canonical(control),
        "different parent or options",
    )
    return check_history(
        rows, kind, previous[1:3], source["held_out"]["progress_from"], 35
    )


def check_history(rows, kind, initial, progress_from, newton_limit):
    """Audit a trace after the caller verifies the settings and committed parent."""
    source, start, *history, decision, end = rows
    require(len(history) % 2 == 1, "missing Newton history")
    require([start, history[0]] == initial, "different initial force")
    residuals = []
    solves = []
    for index, row in enumerate(history):
        require(
            all(
                row[k] == start[k]
                for k in ("schema", "stage", "stage_index", "progress")
            )
            and row["newton_iteration"] == index // 2,
            "wrong iteration",
        )
        if index % 2 == 0:
            force = row["relative_force_residual"]
            require(
                row["kind"] == "newton"
                and math.isfinite(force)
                and force >= 0
                and row["maximum_material_partitions"] > 0,
                "invalid force",
            )
            residuals.append(force)
        else:
            info = row["linear_solve"]
            require(
                row["kind"] == "linear_solved"
                and info["method"] == "csr_gmres_" + kind
                and info["dimension"] == 19320
                and info["stored_nonzeros"] == 861944
                and 0 < info["iterations"] <= 3000
                and 0 <= info["true_relative_residual"] <= 1e-10,
                "invalid linear solve",
            )
            require(0 < info["elapsed_seconds"] < math.inf, "invalid elapsed time")
            solves.append(info)
    require(
        all(
            decision[k] == start[k]
            for k in ("schema", "stage", "stage_index", "progress")
        )
        and decision["reason"] == end["reason"]
        and end["kind"] == "outcome"
        and type(end["accepted"]) is bool
        and len(solves) <= newton_limit,
        "invalid verdict",
    )
    require(all(v > 1e-8 for v in residuals[:-1]), "unexpected extra corrections")
    failed = None
    if end["accepted"]:
        require(
            decision["kind"] == "accepted"
            and len(solves) > 0
            and decision["relative_force_residual"]
            == end["force"]
            == residuals[-1]
            <= 1e-8
            and end["newton"] == decision["newton_iteration"] == len(solves)
            and end["state"] != source["parent"]
            and end["progress"] == start["progress"]
            and end["reason"] == "converged_material_force",
            "invalid acceptance",
        )
    else:
        require(
            decision["kind"] == "rejected"
            and end["progress"] == progress_from
            and end["state"] == source["parent"]
            and residuals[-1] > 1e-8,
            "rejection must restore the parent",
        )
        limit = re.fullmatch(
            r"GMRES iteration limit 3000; true residual=([0-9]+(?:\.[0-9]+)?e[+-]?[0-9]+)",
            end["reason"],
        )
        if limit:
            value = float(limit[1])
            require(
                1e-10 < value < math.inf
                and len(solves) < newton_limit
                and end["newton"] is end["force"] is None
                and decision["relative_force_residual"]
                is decision["newton_iteration"]
                is None
                and decision["linear_solve"] is None,
                "invalid GMRES rejection",
            )
            failed = {"iterations": 3000, "true_relative_residual": value}
        else:
            require(
                len(solves) == newton_limit
                and "Newton iteration limit" in end["reason"],
                "invalid Newton rejection",
            )
    # Compare canonical JSON for the full remaining trace. In particular
    # retain all linear residuals, storage sizes and the final state digest.
    normalized = json.loads(canonical(rows))
    del normalized[0]["binary"]
    for row in normalized[1:]:
        if row.get("linear_solve") is not None:
            del row["linear_solve"]["elapsed_seconds"]
    record = {
        "trace_without_binary_and_timings": hashlib.sha256(
            canonical(normalized)
        ).hexdigest(),
        "state": end["state"],
        "parent": source["parent"],
        "accepted": end["accepted"],
        "final_force": None if failed else residuals[-1],
        "newton": len(solves),
        "gmres_iterations": sum(x["iterations"] for x in solves),
        "max_linear_residual": max(
            (x["true_relative_residual"] for x in solves), default=None
        ),
        "peak_reported_workspace_bytes": max(
            (x["workspace_storage_bytes"] for x in solves), default=None
        ),
        "linear_seconds": math.fsum(x["elapsed_seconds"] for x in solves),
    }
    if failed:
        # No elapsed time or workspace is published for the unsuccessful
        # linear solve. Do not compare the timed prefix to complete solves.
        record["completed_prefix"] = {
            key: record[key]
            for key in (
                "gmres_iterations",
                "max_linear_residual",
                "peak_reported_workspace_bytes",
                "linear_seconds",
            )
        }
        record["last_newton_force"] = residuals[-1]
        record["failed_solve"] = failed
        record["gmres_iterations"] += failed["iterations"]
        record["max_linear_residual"] = failed["true_relative_residual"]
        record["peak_reported_workspace_bytes"] = None
        record["linear_seconds"] = None
    return record


def compare(old, new):
    for build in (old, new):
        require(
            build["plan"] == ["ilut", "ilu0"]
            and build["parent"] == replay.sha(REFERENCE),
            "wrong plan",
        )
    a, b = old["files"], new["files"]
    require(
        hashlib.sha256(canonical(a)).hexdigest() == BASE_MANIFEST
        and a.keys() == b.keys()
        and {n for n in a if a[n] != b[n]} == {"src/linalg.rs"}
        and a["src/linalg.rs"] == BEFORE,
        "unexpected code changes",
    )
    return {"same_except": "src/linalg.rs", "files": len(a)}


def summarize(directory):
    info = {v: load(directory / (v + "-build.json")) for v in VERSIONS}
    summary = compare(*info.values())
    summary["source"] = {v: info[v]["files"]["src/linalg.rs"] for v in VERSIONS}
    summary["runs"] = {}
    for kind in KINDS:
        records = {}
        for version in VERSIONS:
            path = directory / f"{version}-{kind}.jsonl"
            records[version] = check(events(path), kind, info[version]["binary"])
            records[version]["log_sha256"] = replay.sha(path)
        key = "trace_without_binary_and_timings"
        require(records["old"][key] == records["new"][key], "history changed: " + kind)
        if kind == "ilu0":
            archived = events(PREVIOUS / "trial/h9.jsonl")
            require(
                check(archived, kind, archived[0]["binary"])[key]
                == records["new"][key],
                "changed default",
            )
        summary["runs"][kind] = records
    return summary


def retain(old, new, output):
    copies = {}
    for version, directory in zip(VERSIONS, (old, new), strict=True):
        build = load(directory / "build.json")
        exe = (
            directory
            / "target/release/examples"
            / ("replay.exe" if os.name == "nt" else "replay")
        )
        require(
            sources(directory) == build["files"] and replay.sha(exe) == build["binary"],
            "changed build",
        )
        if version == "new":
            require(
                replay.sha(ROOT / "src/linalg.rs") == build["files"]["src/linalg.rs"],
                "different implementation",
            )
        for file in ("build.json", "ilut.jsonl", "ilu0.jsonl"):
            copies[f"{version}-{file}"] = (directory / file).read_bytes()
    output.mkdir(parents=True)
    for name, content in copies.items():
        (output / name).write_bytes(content)
    result = summarize(output)
    (output / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("old", "new", "output"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    print(json.dumps(retain(args.old, args.new, args.output), indent=2))
