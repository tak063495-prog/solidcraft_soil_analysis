"""Check the exact failed trial, the three alternatives and all accepted state fields."""

import argparse
import copy
import gzip
import json
import re
from itertools import combinations
from pathlib import Path

from compare import canonical, events, load, require
from retain_audit import check_settings, summarize
from spacing_audit import verify_loads
from span_fields import state
from stall import FAILED, LAST, MODES, STREAM, check, validate

START, END = 4017 / 4096, 4018 / 4096
PARENT = "71529cdcc958a107f6065f09f6a5bcee03e45b6eb694613e1f6f01380463a5d9"


def compare(logs, binary, settings, last):
    check_settings(settings)
    require(
        logs["original"][1:-1] == last
        and len(last) == 3
        and last[-1]["reason"] == LAST,
        "failed trial not reproduced",
    )
    reports = {}
    for mode in MODES:
        source, *body, outcome = logs[mode]
        controls = copy.deepcopy(settings)
        restart = 300 if mode == "long" else 180
        controls["linear_solver"]["options"]["restart"] = restart
        require(
            source
            == {
                "kind": "source",
                "binary": binary,
                "input": FAILED,
                "mode": mode,
                "ordering": mode if mode in ("rcm", "cm") else "natural",
                "parent": PARENT,
                "settings": controls,
            },
            "changed solver, settings or parent",
        )
        require(body[:2] == last[:2], "different first linearization")
        rows, end = summarize(body, START)
        require(len(rows) == 1 and rows[0]["target"] == END, "wrong trial")
        row = rows[0]
        ok = row["verdict"] == "ok"
        solves = [e["linear_solve"] for e in body if e["kind"] == "linear_solved"]
        require(
            row["newton"] <= 35
            and row["partitions"] == 1
            and all(
                s["method"] == "csr_gmres_ilu0"
                and s["dimension"] == 19320
                and s["stored_nonzeros"] == 861944
                and 0 < s["iterations"] <= 3000
                and 0 <= s["true_relative_residual"] <= 1e-10
                for s in solves
            ),
            "changed limits or linear problem",
        )
        require(
            outcome["kind"] == "outcome"
            and outcome["accepted"] is ok
            and outcome["reason"] == body[-1]["reason"]
            and outcome["progress"] == end
            and outcome["force"] == body[-1]["relative_force_residual"]
            and outcome["newton"] == body[-1]["newton_iteration"],
            "different outcome",
        )
        if ok:
            require(
                end == END
                and outcome["reason"] == "converged_material_force"
                and outcome["newton"] == row["newton"] == len(solves)
                and outcome["force"] == row["force"] <= 1e-8
                and re.fullmatch("[0-9a-f]{64}", outcome["state"])
                and outcome["state"] != PARENT,
                "invalid acceptance",
            )
        else:
            require(end == START and outcome["state"] == PARENT, "rollback mismatch")
        reports[mode] = {
            **row,
            "restart": restart,
            "ordering": source["ordering"],
            "iterations": [s["iterations"] for s in solves],
            "workspace_bytes": max(
                (s["workspace_storage_bytes"] for s in solves), default=None
            ),
            "state": outcome["state"],
        }
    return reports


def audit(work, job, output, verify):
    validate(job)
    build = check(work)
    require(load(work / "build.json") == build, "changed build")
    settings = load(job / "inputs/case.json")["settings"]
    last = [e["progress"] for e in events(job / "progress.jsonl")[-3:]]
    logs = {k: events(work / (k + ".jsonl")) for k in MODES}
    reports = compare(logs, build["binary"], settings, last)
    accepted = {
        k: state(work / (k + "-fields.json"), v["state"], end=END)
        for k, v in reports.items()
        if v["verdict"] == "ok"
    }
    fields = {
        a + "_" + b: verify_loads(accepted[a], accepted[b])
        for a, b in combinations(accepted, 2)
    }
    summary = {
        "input": FAILED,
        "progress_sha256": STREAM,
        "parent": PARENT,
        "reports": reports,
        "fields": fields,
    }
    if not verify:
        output.mkdir()
    for mode, items in logs.items():
        path = output / (mode + ".jsonl.gz")
        raw = b"".join(canonical(e) + b"\n" for e in items)
        if verify:
            require(gzip.decompress(path.read_bytes()) == raw, "different events")
        else:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
    for name, obj in (("summary", summary), ("build", build)):
        path = output / (name + ".json")
        raw = (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode()
        if verify:
            require(path.read_bytes() == raw, "different report")
        else:
            with path.open("xb") as f:
                f.write(raw)
    for mode, row in reports.items():
        print(mode, row["verdict"], row["linear"], row["workspace_bytes"])
    for pair, value in fields.items():
        print(
            pair,
            value["last_return"]["mismatches"],
            *(
                value["fields"][k]["relative_norm"]
                for k in (
                    "displacement_m",
                    "effective_stress_compression_positive_kpa",
                    "equivalent_plastic_strain",
                )
            ),
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "job", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    audit(a.work, a.job, a.output, a.check)
