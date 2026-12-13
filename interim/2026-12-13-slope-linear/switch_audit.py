"""Verify a switch at restart three without resetting the GMRES iteration budget."""

import argparse
import copy
import gzip
import json
import re
from pathlib import Path

import switch
from compare import canonical, events, load, require
from experiment import HERE
from recheck_audit import write
from retain_audit import check_settings, summarize
from spacing_audit import verify_loads
from span_fields import state
from stall_audit import OLD, RETAINED

TRIALS = {
    "retained": (RETAINED, HERE / "retained-stall-evidence", "ilut"),
    "previous": (OLD, HERE / "stall-evidence", "long"),
}


def reference(mode):
    spec, directory, alternative = TRIALS[mode]
    archive = load(directory / "summary.json")
    src, *body, outcome = [
        json.loads(line)
        for line in gzip.decompress(
            (directory / "original.jsonl.gz").read_bytes()
        ).splitlines()
    ]
    check_settings(src["settings"])
    require(
        src["parent"] == spec.parent == archive["parent"]
        and src["input"] == spec.digest == archive["input"]
        and src["binary"] == load(directory / "build.json")["binary"]
        and src["mode"] == "original"
        and src["settings"].get("geostatic_retain_iterate", False) is spec.retained
        and not src["settings"].get("geostatic_recheck_step")
        and len(body) == 3
        and body[-1]["reason"] == spec.reason
        and outcome["accepted"] is False
        and outcome["state"] == spec.parent
        and outcome["progress"] == spec.start
        and archive["progress_sha256"] == spec.stream,
        "invalid control evidence",
    )
    return src, body, archive["reports"][alternative]


def verify_solve(s):
    n = s["iterations"]
    require(
        type(n) is int
        and 0 < n <= 3000
        and s["dimension"] == 19320
        and s["stored_nonzeros"] == 861944
        and 0 <= s["true_relative_residual"] <= 1e-10,
        "unexpected linear system or tolerance",
    )
    switched = n > 900
    require(
        s["restarts"] == (n - 1) // 300
        and s["method"]
        == ("csr_gmres_ilu0_then_ilut" if switched else "csr_gmres_ilu0"),
        "wrong switch or restart count",
    )
    return switched


def compare(mode, trace, binary):
    spec, _, alternative = TRIALS[mode]
    original, last, control = reference(mode)
    expected = copy.deepcopy(original)
    expected.update(mode=mode, binary=binary)
    expected["settings"]["linear_solver"]["options"].update(
        restart=300,
        ilut={"drop_tolerance": 0.001, "fill_limit": 200},
        ilut_after_restarts=3,
    )
    source, *body, outcome = trace
    require(
        source == expected and body[:2] == last[:2],
        "different starting system or settings",
    )
    solves = []
    switched = []
    clean = []
    for event in body:
        if event["kind"] == "linear_solved":
            info = event["linear_solve"]
            switched.append(verify_solve(info))
            solves.append(info)
            # Earlier single-method summarizer checks one method throughout.
            # The individual methods and restart counts have just been verified.
            event = event | {"linear_solve": info | {"method": "csr_gmres_ilu0"}}
        clean.append(event)
    rows, end = summarize(clean, spec.start)
    require(len(rows) == 1 and rows[0]["target"] == spec.end, "wrong increment")
    row = rows[0]
    accepted = row["verdict"] == "ok"
    require(
        outcome["kind"] == "outcome"
        and outcome["accepted"] is accepted
        and outcome["progress"] == end
        and outcome["reason"] == body[-1]["reason"]
        and outcome["force"] == body[-1]["relative_force_residual"]
        and outcome["newton"] == body[-1]["newton_iteration"]
        and row["newton"] <= 35,
        "inconsistent terminal record",
    )
    if accepted:
        require(
            end == spec.end
            and outcome["newton"] == len(solves) == row["newton"]
            and 0 <= outcome["force"] == row["force"] <= 1e-8
            and outcome["reason"] == "converged_material_force"
            and re.fullmatch("[0-9a-f]{64}", outcome["state"])
            and outcome["state"] != spec.parent,
            "unconfirmed acceptance",
        )
    else:
        require(
            end == spec.start and outcome["state"] == spec.parent, "failed rollback"
        )
    return {
        **row,
        "parent": spec.parent,
        "input": spec.digest,
        "state": outcome["state"],
        "comparison": alternative,
        "control": control,
        "iterations": [s["iterations"] for s in solves],
        "switched": switched,
        "workspace_bytes": max(
            (s["workspace_storage_bytes"] for s in solves), default=None
        ),
    }


def audit(work, jobs, controls, output, verify):
    build = switch.check(work)
    require(build == load(work / "build.json"), "changed build")
    reports = {}
    logs = {}
    for mode, (spec, _, alt) in TRIALS.items():
        job = jobs[mode]
        switch.MODES[mode].validate(job)
        src, last, control = reference(mode)
        require(
            load(job / "inputs/case.json")["settings"] == src["settings"]
            and [e["progress"] for e in events(job / "progress.jsonl")[-3:]] == last,
            "different failed trial",
        )
        trace = events(work / (mode + ".jsonl"))
        report = compare(mode, trace, build["binary"])
        if report["verdict"] == "ok":
            initial = state(
                controls[mode] / (alt + "-fields.json"), control["state"], end=spec.end
            )
            actual = state(
                work / (mode + "-fields.json"), report["state"], end=spec.end
            )
            report["fields"] = verify_loads(initial, actual)
            del initial, actual
        else:
            require(
                not (work / (mode + "-fields.json")).exists(),
                "unexpected state on rejection",
            )
        reports[mode] = report
        logs[mode] = b"".join(canonical(e) + b"\n" for e in trace)
        print(
            mode,
            report["verdict"],
            report["iterations"],
            sum(report["switched"]),
            flush=True,
        )
    if not verify:
        output.mkdir()
    for mode, raw in logs.items():
        write(output / (mode + ".jsonl.gz"), raw, verify)
    for name, result in (("build", build), ("summary", reports)):
        write(
            output / (name + ".json"),
            (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "retained", "previous", "ilut", "long", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    audit(
        a.work,
        {"retained": a.retained, "previous": a.previous},
        {"retained": a.ilut, "previous": a.long},
        a.output,
        a.check,
    )
