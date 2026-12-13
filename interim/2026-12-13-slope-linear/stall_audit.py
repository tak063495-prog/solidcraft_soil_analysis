"""Check the exact failed trial, the three alternatives and all accepted state fields."""

import argparse
import copy
import gzip
import json
import re
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import retained_stall
import stall
from compare import canonical, events, load, require
from retain_audit import check_settings, summarize
from spacing_audit import verify_loads
from span_fields import state
from stall import FAILED, LAST, MODES, STREAM

START, END = 4017 / 4096, 4018 / 4096
PARENT = "71529cdcc958a107f6065f09f6a5bcee03e45b6eb694613e1f6f01380463a5d9"


@dataclass(frozen=True)
class Trial:
    start: float
    end: float
    parent: str
    digest: str
    reason: str
    modes: tuple
    stream: str
    retained: bool


OLD = Trial(START, END, PARENT, FAILED, LAST, MODES, STREAM, False)
RETAINED = Trial(
    4016 / 4096,
    4017 / 4096,
    "046f3719deefbcb9753c9d31549861c60c4f042adbd30e66f2551a22a0471582",
    retained_stall.FAILED,
    retained_stall.LAST,
    retained_stall.MODES,
    retained_stall.STREAM,
    True,
)


def compare(logs, binary, settings, last, *, trial=OLD):
    check_settings(settings)
    require(
        settings.get("geostatic_retain_iterate", False) is trial.retained
        and not settings.get("geostatic_recheck_step")
        and "ilut" not in settings["linear_solver"]["options"]
        and set(logs) == set(trial.modes),
        "wrong source settings or modes",
    )
    require(
        logs["original"][1:-1] == last
        and len(last) == 3
        and last[-1]["reason"] == trial.reason,
        "failed trial not reproduced",
    )
    reports = {}
    for mode in trial.modes:
        source, *body, outcome = logs[mode]
        controls = copy.deepcopy(settings)
        restart = {"long": 300, "maximum": 500}.get(mode, 180)
        controls["linear_solver"]["options"]["restart"] = restart
        method = "csr_gmres_ilu0"
        if mode == "ilut":
            method = "csr_gmres_ilut"
            controls["linear_solver"]["options"]["ilut"] = {
                "drop_tolerance": 0.001,
                "fill_limit": 200,
            }
        require(
            source
            == {
                "kind": "source",
                "binary": binary,
                "input": trial.digest,
                "mode": mode,
                "ordering": mode if mode in ("rcm", "cm") else "natural",
                "parent": trial.parent,
                "settings": controls,
            },
            "changed solver, settings or parent",
        )
        require(body[:2] == last[:2], "different first linearization")
        rows, end = summarize(body, trial.start, method=method)
        require(len(rows) == 1 and rows[0]["target"] == trial.end, "wrong trial")
        row = rows[0]
        ok = row["verdict"] == "ok"
        solves = [e["linear_solve"] for e in body if e["kind"] == "linear_solved"]
        require(
            row["newton"] <= 35
            and (row["partitions"] == 1 or (trial.retained and row["partitions"] >= 1))
            and all(
                s["method"] == method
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
                end == trial.end
                and outcome["reason"] == "converged_material_force"
                and outcome["newton"] == row["newton"] == len(solves)
                and outcome["force"] == row["force"] <= 1e-8
                and re.fullmatch("[0-9a-f]{64}", outcome["state"])
                and outcome["state"] != trial.parent,
                "invalid acceptance",
            )
        else:
            require(
                end == trial.start and outcome["state"] == trial.parent,
                "rollback mismatch",
            )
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


def audit(work, job, output, verify, *, trial=OLD):
    probe = retained_stall if trial.retained else stall
    probe.validate(job)
    build = probe.check(work)
    require(load(work / "build.json") == build, "changed build")
    settings = load(job / "inputs/case.json")["settings"]
    last = [e["progress"] for e in events(job / "progress.jsonl")[-3:]]
    logs = {k: events(work / (k + ".jsonl")) for k in trial.modes}
    reports = compare(logs, build["binary"], settings, last, trial=trial)
    accepted = {
        k: state(work / (k + "-fields.json"), v["state"], end=trial.end)
        for k, v in reports.items()
        if v["verdict"] == "ok"
    }
    fields = {
        a + "_" + b: verify_loads(accepted[a], accepted[b])
        for a, b in combinations(accepted, 2)
    }
    summary = {
        "input": trial.digest,
        "progress_sha256": trial.stream,
        "parent": trial.parent,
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
    cli.add_argument(
        "--retained",
        action="store_true",
        help="check the 4016/4096 retained-iterate stop",
    )
    a = cli.parse_args()
    audit(a.work, a.job, a.output, a.check, trial=RETAINED if a.retained else OLD)
