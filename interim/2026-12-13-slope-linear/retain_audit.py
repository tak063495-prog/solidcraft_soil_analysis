"""Compare the archived 19→20 interval with the displacement-retention probe."""

import argparse
import copy
import gzip
import json
import sys
from pathlib import Path

from compare import canonical, events, load, require
from experiment import HERE, PREVIOUS, ROOT, replay
from paths import compress, progress
from retain import DIGEST, REFERENCE, REVISION, check
from span_fields import compare_states, state, validate_state

sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(PREVIOUS))
from secant_strain import partitions
from slope_section import checked_history, read_snapshot, verified_job

START = 0.947265625
WIDTH = 1 / 512
CROSSING = 3928 / 4096


def normalized(item):
    event = copy.deepcopy(item)
    if event.get("linear_solve"):
        event["linear_solve"].pop("elapsed_seconds")
    return event


def summarize(events, start=START, *, method="csr_gmres_ilu0"):
    rows = progress.rows(iter(events), True)
    require(rows and all(r["tag"] != "open" for r in rows), "incomplete interval")
    result = []
    last = start
    for row in rows:
        data = compress(row, method=method)
        require(
            data["from"] in (None, last) and last < data["to"] <= 1, "bad continuation"
        )
        require(
            len(row["sweeps"]) == 1 and row["sweeps"][0]["target"] == data["to"],
            "wrong Newton target",
        )
        steps = row["sweeps"][0]["steps"]
        residuals = [s["solves"][0]["residual"] for s in steps if s["solves"]]
        result.append(
            {
                "start": last,
                "target": data["to"],
                "verdict": data["tag"],
                "newton": len(steps) - 1,
                "force": data["force"][-1],
                "linear": sum(data["linear"]) + data["limit"],
                "linear_max": max(residuals, default=None),
                "partitions": max(data["parts"]),
            }
        )
        if data["tag"] == "ok":
            last = data["to"]
    return result, last


def separate(probe, reference):
    steps = []
    restarts = []
    first = None
    last = None
    for i, e in enumerate(probe):
        if e["kind"] != "partition_restart":
            steps.append(e)
            if e["kind"] == "newton":
                last = e
            continue
        require(
            last
            and steps[-1]["kind"] == "linear_solved"
            and i + 1 < len(probe)
            and probe[i + 1]["kind"] == "newton",
            "unpaired restart",
        )
        following = probe[i + 1]
        require(
            last["progress"]
            == steps[-1]["progress"]
            == e["progress"]
            == following["progress"]
            and e["iteration"]
            == last["newton_iteration"]
            == steps[-1]["newton_iteration"]
            == following["newton_iteration"] - 1
            and last["relative_force_residual"] == e["previous_relative"]
            and following["maximum_material_partitions"] == e["maximum_proposed"]
            and last["maximum_material_partitions"] <= e["maximum_proposed"]
            and type(e["retain"]) is bool
            and (not e["retain"] or e["maximum_required"] <= e["maximum_proposed"]),
            "inconsistent partition event",
        )
        if first is None and e["retain"]:
            first = len(steps)
        restarts.append(e)
    require(
        first is not None
        and list(map(normalized, reference[:first]))
        == list(map(normalized, steps[:first])),
        "different path before first retained displacement",
    )
    return steps, first, restarts


def check_settings(settings):
    options = settings["linear_solver"]["options"]
    require(
        settings["relative_force_tolerance"] == 1e-8
        and settings["relative_linear_tolerance"] == 1e-10
        and settings["geostatic_secant"]
        and not settings.get("geostatic_aitken")
        and settings["minimum_increment"] == 1 / 4096
        and settings["tangent_perturbation"] == 1e-9
        and settings["maximum_newton_iterations"] == 35
        and options["restart"] == 180
        and options["maximum_iterations"] == 3000,
        "unexpected settings",
    )


def compare(reference, trial):
    source, *events, outcome = trial
    require(
        source["kind"] == "source"
        and source["result"] == DIGEST
        and outcome["kind"] == "outcome",
        "wrong run",
    )
    check_settings(source["settings"])
    steps, first, restarts = separate(events, reference)
    control, end = summarize(reference)
    candidate, point = summarize(steps)
    require(
        len(control) == 8
        and all(
            r["target"] == START + (i + 1) * WIDTH and r["verdict"] == "ok"
            for i, r in enumerate(control)
        ),
        "wrong reference",
    )
    require(
        len(candidate) == outcome["attempts"]
        and point == outcome["progress"]
        and sum(r["verdict"] == "ok" for r in candidate) == outcome["accepted"] <= 8,
        "wrong outcome",
    )
    return {
        "reference": control,
        "candidate": candidate,
        "identical_prefix_events": first,
        "matched": point == end,
        "restarts": len(restarts),
        "retained": sum(e["retain"] for e in restarts),
        "crossing": next(r for r in control if r["target"] == CROSSING),
    }


def reference_trace(job, archive, *, following=False):
    binding, status = progress.diag.job_header(job)
    require(
        status["job_id"] == REFERENCE["job_id"]
        and binding["identity"] == REFERENCE["identity"],
        "different job",
    )
    info = verified_job(
        (archive / "job.json").read_bytes(), REFERENCE["files_sha256"]["mesh.json"]
    )
    require(info["job_id"] == status["job_id"], "different archive")
    pointer, run = read_snapshot(archive, info)
    require(pointer["generation"] == 20, "wrong generation")
    trials = checked_history(run, 160, [])
    stream = list(progress.diag.job_events(job, status, {}, published_prefix=True))
    accepted = [
        i + 1
        for i, e in enumerate(stream)
        if e["kind"] == "accepted" and e["stage_index"] == 0
    ]
    interval = stream[accepted[151] : accepted[159]]
    require(stream[accepted[151] - 1]["progress"] == START, "wrong origin")
    partitions(trials, stream[: accepted[159]])
    if following:
        extra = stream[accepted[159] :]
        end = next(
            (i for i, e in enumerate(extra) if e["kind"] in ("accepted", "rejected")),
            None,
        )
        require(end is not None, "unresolved next attempt")
        interval = extra[: end + 1]
    return interval, run["geostatic"]["last_committed"], pointer


def audit(job, archive, work, output, verify):
    meta = check(work)
    require(
        load(work / "build.json") == meta
        and meta["revision"] == REVISION
        and meta["files"]["src/stages/trial.rs"] == replay.sha(HERE / "retain.rs"),
        "changed build",
    )
    trial = events(work / "retain.jsonl")
    require(
        trial[0]["binary"] == meta["binary"]
        and trial[0]["settings"] == load(job / "inputs/case.json")["settings"],
        "different controls",
    )
    reference, original, pointer = reference_trace(job, archive)
    summary = compare(reference, trial)
    if summary["matched"]:
        end = summary["reference"][-1]["target"]
        left = validate_state(original, end=end)
        right = state(work / "candidate-fields.json", trial[-1]["state"], end=end)
        fields = compare_states(left, right)
        for name in (
            "applied_nodal_load_kn",
            "excavation_release_load_kn",
            "geostatic_release_load_kn",
        ):
            require(
                fields["fields"][name]["max_absolute"] == 0, "different applied loads"
            )
        summary["fields"] = fields
    if not verify:
        output.mkdir()
    for name, records in (("reference", reference), ("candidate", trial)):
        data = b"".join(canonical(item) + b"\n" for item in records)
        path = output / (name + ".jsonl.gz")
        if verify:
            require(
                gzip.decompress(path.read_bytes()) == data, "different recorded events"
            )
        else:
            path.write_bytes(gzip.compress(data, mtime=0))
    for name, obj in (("build", meta), ("target", pointer), ("summary", summary)):
        path = output / (name + ".json")
        data = (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode()
        if verify:
            require(path.read_bytes() == data, "different " + name)
        else:
            path.write_bytes(data)
    print(summary["matched"], summary["retained"], summary["restarts"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "archive", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.job, args.archive, args.work, args.output, args.check)
