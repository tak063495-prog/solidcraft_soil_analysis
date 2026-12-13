"""Inspect the recorded attempt history of a soil-fem solve-stages run, including failures.

Uses streaming JSON events. State vectors, mesh data and full material histories
are never assembled. This is a diagnostic, not a mechanical verification.
"""

import argparse
import hashlib
import json
import math
import mmap
import re
import sys
from collections import Counter
from itertools import islice
from pathlib import Path

import ijson

TEMPLATE = Path(__file__).with_name("stage_diagnostics.html")
GEO = "geostatic_equilibration"
OK = "converged_material_force"
INJECTED = "verification_injected_rejection_after_convergence"


def fields(names):
    return dict.fromkeys(names.split(), True)


# Stage names are arbitrary JSON object keys, including periods and the word
# "item". Match their values with a fixed schema, never as parser prefixes.
REFINEMENTS = object()
REFINEMENT = fields("minimum_increment minimum_contact_substeps weight_closed_slip")
ATTEMPT = {
    **fields(
        "stage progress_from progress_to accepted reason newton_iterations "
        "relative_force_residual committed_state_unchanged_on_rejection"
    ),
    "linear_solves": [fields("method iterations true_relative_residual")],
    "joint_path_error": fields(
        "slip_budget_m dissipation_budget_kpa_m maximum_slip_error_m "
        "maximum_dissipation_error_kpa_m hidden_midpoint_switch_points "
        "endpoint_disagreement_points proposed_increment"
    ),
}
SELECT = {
    **fields("schema complete failure_reason"),
    "ground": {"initialization": fields("relative_equilibrium_tolerance")},
    "case": {
        "schema": True,
        "settings": {
            **fields(
                "relative_force_tolerance relative_linear_tolerance "
                "maximum_newton_iterations minimum_increment"
            ),
            "boundary_refinements": REFINEMENTS,
        },
        "joint_system": {
            "global_step_control": {
                "path_error": fields(
                    "minimum_contact_substeps contact_history_bisection resolve_slip_path"
                )
            }
        },
        "stages": [fields("kind name")],
    },
    "provenance": fields(
        "mesh_sha256 ground_sha256 case_sha256 solver_binary_sha256 solver_version"
    ),
    "frames": [fields("name relative_force_residual")],
    "attempts": [ATTEMPT],
    "continuation": fields("stage_index stage_attempts progress"),
    "geostatic": {
        **fields(
            "complete progress failure_reason final_relative_physical_force_residual"
        ),
        "attempts": [ATTEMPT],
    },
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


ROOT = {**SELECT, "identity": SELECT["provenance"], "run_sha256": True, "run": SELECT}


def checkpoint_payload(f, root):
    """Check the exact native serialization, never reformat float literals.

    The native writer emits run last. Whitespace outside strings is the only
    difference from the bytes hashed by serde_json::to_writer. This comparison
    is for corruption detection only. The solver still owns restart validation.
    """
    require(
        set(root) == {"schema", "identity", "run_sha256", "run"}
        and root["schema"] == "soil-fem-checkpoint/1",
        "unexpected checkpoint wrapper",
    )
    run = root["run"]
    require(
        root["identity"] == run["provenance"]
        and run["complete"] is False
        and run["failure_reason"] == "checkpoint_requested",
        "checkpoint identity or pause mismatch",
    )
    digest = hashlib.sha256()
    with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        boundary = re.search(
            rb'"run_sha256"\s*:\s*"[0-9a-f]{64}"\s*,\s*"run"\s*:\s*(?=\{)', raw
        )
        require(boundary, "expected a native checkpoint in original field order")
        # The first parser already checked the structure. Keep the final
        # brace of the run and leave out only the outer wrapper's closing brace.
        end = raw.rfind(b"}")
        tokens = re.compile(rb'"(?:[^"\\]|\\.)*"|[^"\s]+')
        for match in tokens.finditer(raw, boundary.end(), end):
            digest.update(match[0])
    require(
        digest.hexdigest() == root["run_sha256"], "checkpoint history checksum mismatch"
    )
    return run


class HashedSource:
    def __init__(self, source):
        self.source = source
        self.digest = hashlib.sha256()

    def read(self, n):
        block = self.source.read(n)
        self.digest.update(block)
        return block


def selected(events, token, spec):
    kind, value = token
    if spec is None:
        # Skip unselected objects without treating user-provided map keys as
        # dotted parser prefixes. No recursion into material histories.
        if kind in ("start_map", "start_array"):
            depth = 1
            for tag, _ in events:
                if tag in ("start_map", "start_array"):
                    depth += 1
                elif tag in ("end_map", "end_array"):
                    depth -= 1
                    if depth == 0:
                        return None
            raise ValueError("truncated value")
        return None
    if kind == "null":
        return None
    if spec is True:
        require(kind in ("boolean", "string", "number"), "expected scalar field")
        return value
    if isinstance(spec, list):
        require(kind == "start_array", "expected an array")
        values = []
        for item in events:
            if item[0] == "end_array":
                return values
            values.append(selected(events, item, spec[0]))
        raise ValueError("truncated array")
    require(kind == "start_map", "expected an object")
    out = {}
    for event, key in events:
        if event == "end_map":
            return out
        require(event == "map_key", "expected object key")
        require(key not in out, "duplicate diagnostic field: " + key)
        if spec is REFINEMENT:
            require(key in spec, "unknown boundary refinement field")
        child = REFINEMENT if spec is REFINEMENTS else spec.get(key)
        item = selected(events, next(events), child)
        if child is not None:
            out[key] = item
    raise ValueError("truncated object")


def read(source):
    stream = HashedSource(source)
    events = iter(ijson.basic_parse(stream, use_float=True))
    try:
        data = selected(events, next(events), ROOT)
    except StopIteration as exc:
        raise ValueError("empty or truncated result") from exc
    require(next(events, None) is None, "multiple JSON documents")
    return data, stream.digest.hexdigest()


def number(x, *, positive=False):
    require(
        type(x) in (int, float)
        and math.isfinite(x)
        and (x > 0 if positive else x >= 0),
        "expected a finite nonnegative number",
    )
    return x


def count(x):
    require(type(x) is int and x >= 0, "invalid iteration count")
    return x


def string(x):
    require(isinstance(x, str) and x.strip(), "expected a nonempty string")
    return x


def gmres_limit(reason):
    """Read the one failed solve absent from the completed linear reports."""
    match = re.fullmatch(
        r"GMRES iteration limit (\d+); true residual=([0-9.+\-eE]+)", reason
    )
    if not match:
        return None
    iterations = int(match[1])
    require(iterations > 0, "invalid GMRES limit")
    return {"iterations": iterations, "residual": number(float(match[2]))}


def classify(reason):
    if reason == INJECTED:
        return "verification"
    if reason.startswith("GMRES iteration limit"):
        return "gmres"
    if "Newton iteration limit" in reason or reason.startswith(
        "mixed MCC Newton limit:"
    ):
        return "newton"
    if reason in ("joint_global_path_error_cutback", "joint_arc_length_corrector"):
        return "path"
    if reason == "joint_global_switch_cutback":
        return "switch"
    if "line search" in reason.lower():
        return "lineSearch"
    if "material update failed" in reason:
        return "material"
    if reason.startswith("geostatic initial strain"):
        return "strain"
    return "other"


def path_error(a):
    if not a:
        return None
    values = {
        "slip": number(a["maximum_slip_error_m"])
        / number(a["slip_budget_m"], positive=True),
        "dissipation": number(a["maximum_dissipation_error_kpa_m"])
        / number(a["dissipation_budget_kpa_m"], positive=True),
        "hidden": count(a["hidden_midpoint_switch_points"]),
        "disagree": count(a["endpoint_disagreement_points"]),
    }
    if a.get("proposed_increment") is not None:
        values["proposal"] = number(a["proposed_increment"], positive=True)
    return values


def attempt(a, progress):
    start, end = number(a["progress_from"]), number(a["progress_to"])
    require(start == progress and start < end <= 1, "discontinuous trial history")
    accepted = a["accepted"]
    reason = string(a["reason"])
    require(
        type(accepted) is bool and accepted == (reason == OK), "inconsistent decision"
    )
    if not accepted:
        require(
            a["committed_state_unchanged_on_rejection"] is True,
            "rejected trial did not preserve the committed state",
        )
    tag = "ok" if accepted else classify(reason)
    force = a["relative_force_residual"]
    iterations = a["newton_iterations"]
    if accepted or force is not None:
        number(force)
    if accepted or iterations is not None:
        count(iterations)
    # A failed Newton solve may report its last residual in the error only.
    # A GMRES true residual belongs to the linear system, never to material force.
    parsed = False
    if tag == "newton" and force is None:
        end_force = re.search(r"material force residual=([0-9.+\-eE]+)$", reason)
        if end_force:
            force = number(float(end_force.group(1)))
            parsed = True
    gmres = gmres_limit(reason)
    reports = a.get("linear_solves", [])
    linear = {
        "count": len(reports),
        "failedIterations": gmres["iterations"] if gmres else None,
        "failedResidual": gmres["residual"] if gmres else None,
        "iterations": sum(count(v["iterations"]) for v in reports) if reports else None,
        "maximumResidual": max(
            (number(v["true_relative_residual"]) for v in reports), default=None
        ),
        "methods": sorted({string(v["method"]) for v in reports}),
    }
    return {
        "start": start,
        "target": end,
        "committed": end if accepted else start,
        "width": end - start,
        "tag": tag,
        "reason": reason,
        "newton": iterations,
        "force": force,
        "fromMessage": parsed,
        "linear": linear,
        "path": path_error(a.get("joint_path_error")),
    }


def phase(name, kind, trials, frame, finished):
    rows = []
    progress = 0.0
    for trial in trials:
        require(trial["stage"] == name, "wrong stage in attempt history")
        row = attempt(trial, progress)
        progress = row["committed"]
        rows.append(row)
    if finished and kind != "initial_k0":
        require(
            progress >= 1.0 - 1e-12, "completed stage is missing accepted increments"
        )
    if frame is not None:
        expected = name if kind != "geostatic" else "initial_equilibrated"
        require(frame["name"] == expected, "frame name differs from input")
        number(frame["relative_force_residual"])
    counts = Counter(r["tag"] for r in rows)
    return {
        "name": name,
        "kind": kind,
        "finished": finished,
        "progress": None if kind == "initial_k0" else progress,
        "frameForce": None if frame is None else frame["relative_force_residual"],
        "accepted": counts["ok"],
        "rejected": len(rows) - counts["ok"],
        "verification": counts["verification"],
        "reasons": {key: n for key, n in counts.items() if key != "ok"},
        "trials": rows,
    }


def integration_limits(case, phases):
    """Resolve the settings used by each stage, keeping stage zero independent."""
    settings = case["settings"]
    global_minimum = settings["minimum_increment"]
    refinements = settings.get("boundary_refinements", {})
    joint = case.get("joint_system") or {}
    control = joint.get("global_step_control") or {}
    path = control.get("path_error")
    require(isinstance(refinements, dict), "invalid boundary refinements")
    if not refinements and not path:
        return
    require(isinstance(path, dict), "missing JOINT path error control")
    base = path.get("minimum_contact_substeps")
    if base is not None:
        require(1 <= count(base) <= 50_000, "invalid JOINT substep floor")
        if phases[0]["kind"] == "geostatic":
            phases[0]["minimumContactSubsteps"] = base
    eligible = {s["name"] for s in case["stages"] if s["kind"] == "boundary"}
    require(refinements.keys() <= eligible, "unknown boundary stage")
    for phase, stage in zip(phases[1:], case["stages"], strict=True):
        name = stage["name"]
        row = refinements.get(name, {})
        require(isinstance(row, dict), "invalid boundary refinement")
        minimum = row.get("minimum_increment")
        floor = row.get("minimum_contact_substeps")
        weight = row.get("weight_closed_slip", False)
        require(type(weight) is bool, "invalid closed slip setting")
        if weight:
            require(
                path.get("resolve_slip_path") is True,
                "weight_closed_slip requires resolve_slip_path",
            )
            phase["weightClosedSlip"] = True
        if name in refinements:
            require(
                minimum is not None or floor is not None or weight,
                "empty boundary refinement",
            )
        if minimum is not None:
            require(
                number(minimum, positive=True) <= global_minimum,
                "coarser minimum increment",
            )
            phase["minimumIncrement"] = minimum
        if floor is not None:
            require(
                not path.get("contact_history_bisection", False)
                and (base or 1) <= count(floor) <= 50_000,
                "invalid boundary substep floor",
            )
        if floor is not None or base is not None:
            phase["minimumContactSubsteps"] = floor if floor is not None else base


def summarize(run):
    require(isinstance(run, dict), "expected a stage result")
    mixed = re.fullmatch(
        r"soil-fem-(mixed|projected)-mcc-stage-result/[12]", run["schema"]
    )
    if mixed:
        require(
            run["case"]["schema"] == f"soil-fem-{mixed[1]}-mcc-stages/1",
            "different MCC stage case and result",
        )
    else:
        require(
            re.fullmatch(r"soil-fem-stage-result/(?:[1-9]|1[0-5])", run["schema"]),
            "expected solve-stages result /1 through /15 or mixed/projected MCC /1 or /2",
        )
    complete = run["complete"]
    failure = run["failure_reason"]
    require(type(complete) is bool, "invalid completion flag")
    if complete:
        require(failure is None, "completed result has a failure")
    else:
        string(failure)
    provenance = run["provenance"]
    for key in SELECT["provenance"]:
        if key == "solver_version":
            string(provenance[key])
            continue
        require(
            re.fullmatch(r"[0-9a-f]{64}", provenance[key]), "invalid provenance hash"
        )
    settings = run["case"]["settings"]
    for key in (
        "relative_force_tolerance",
        "relative_linear_tolerance",
        "minimum_increment",
    ):
        number(settings[key], positive=True)
    count(settings["maximum_newton_iterations"])
    stages = run["case"]["stages"]
    names = [string(s["name"]) for s in stages]
    require(len(set(names)) == len(names), "duplicate stage name")
    frames = run["frames"]
    trials = run["attempts"]
    geo = run.get("geostatic")
    if geo is not None:
        ready = geo["complete"]
        require(
            type(ready) is bool and ready == bool(frames), "initial state flag mismatch"
        )
        initial = phase(
            GEO, "geostatic", geo["attempts"], frames[0] if ready else None, ready
        )
        require(
            initial["progress"] == number(geo["progress"]), "initial progress mismatch"
        )
        require(
            ready or (not trials and not complete),
            "construction without initial equilibrium",
        )
        if geo.get("final_relative_physical_force_residual") is not None:
            initial["physicalForce"] = number(
                geo["final_relative_physical_force_residual"]
            )
    else:
        require(frames, "missing initial frame")
        ready = True
        initial = phase("initial_k0", "initial_k0", [], frames[0], True)
    initial["forceTolerance"] = min(
        settings["relative_force_tolerance"],
        number(
            run["ground"]["initialization"]["relative_equilibrium_tolerance"],
            positive=True,
        ),
    )
    phases = [initial]
    require(
        len(frames) <= len(stages) + 1
        and (not complete or len(frames) == len(stages) + 1),
        "stage/frame count mismatch",
    )
    index = 0
    for i, s in enumerate(stages, 1):
        first = index
        while index < len(trials) and trials[index]["stage"] == s["name"]:
            index += 1
        done = i < len(frames)
        require(
            index == first or (ready and i <= len(frames)),
            "attempts beyond unfinished stage",
        )
        phases.append(
            phase(
                s["name"],
                string(s["kind"]),
                trials[first:index],
                frames[i] if done else None,
                done,
            )
        )
    require(index == len(trials), "unknown or reordered stage")
    integration_limits(run["case"], phases)
    for p in phases[1:]:
        p["forceTolerance"] = settings["relative_force_tolerance"]
    stopped = None if complete else len(frames)
    continuation = run.get("continuation")
    if continuation is not None:
        require(
            failure == "checkpoint_requested" and ready, "inconsistent continuation"
        )
        position = count(continuation["stage_index"]) + 1
        require(
            position == stopped and 0 < position < len(phases), "wrong paused stage"
        )
        current = phases[position]
        require(
            number(continuation["progress"]) == current["progress"]
            and count(continuation["stage_attempts"]) == len(current["trials"]),
            "wrong continuation progress",
        )
    elif failure == "checkpoint_requested":
        require(
            geo and not trials and geo.get("failure_reason") == failure,
            "missing continuation",
        )
        stopped = 0
    if not complete:
        require(stopped < len(phases), "no unfinished stage")

    return {
        "schema": "soil-fem-attempt-diagnostics/1",
        "resultSchema": run["schema"],
        "provenance": provenance,
        "status": "complete"
        if complete
        else "checkpoint"
        if failure == "checkpoint_requested"
        else "incomplete",
        "failure": failure,
        "stoppedPhase": stopped,
        "settings": settings,
        "phases": phases,
        "accepted": sum(p["accepted"] for p in phases),
        "rejected": sum(p["rejected"] for p in phases),
        "verification": sum(p["verification"] for p in phases),
        "frameCount": len(frames),
        "mechanicsVerified": False,
    }


def result_data(source):
    before = source.stat()
    with source.open("rb") as f:
        root, digest = read(f)
        checkpoint = "run" in root
        run = checkpoint_payload(f, root) if checkpoint else root
    after = source.stat()
    require(
        (before.st_size, before.st_mtime_ns, before.st_ino)
        == (after.st_size, after.st_mtime_ns, after.st_ino),
        "result changed while reading",
    )
    data = summarize(run)
    data.update(
        filename=source.name, sha256=digest, checkpointChecksumChecked=checkpoint
    )
    return data


def job_json(raw):
    def unique(items):
        obj = dict(items)
        require(len(obj) == len(items), "duplicate key in job record")
        return obj

    return json.loads(raw, object_pairs_hook=unique)


def job_events(folder, status, trace, *, published_prefix=False):
    digest = hashlib.sha256()
    last = None
    n = 0
    published = count(status["progress_events"])
    # A live writer flushes the event before publishing status. Its tail may
    # include a half-written line. Final artifact checks always read to EOF.
    if published_prefix and published == 0:
        require(status["last_progress"] is None, "unexpected start event")
        trace.update(events=0, sha256=digest.hexdigest())
        return
    with (folder / "progress.jsonl").open("rb") as f:
        lines = islice(f, published) if published_prefix else f
        for n, line in enumerate(lines, 1):
            digest.update(line)
            row = job_json(line)
            require(
                line.endswith(b"\n")
                and row["schema"] == "soil-fem-stages-job-progress/1"
                and row["job_id"] == status["job_id"]
                and count(row["sequence"]) == n,
                "incomplete or foreign progress stream",
            )
            last = row["progress"]
            require(
                last["schema"] == "soil-fem-stage-progress/1",
                "unexpected progress schema",
            )
            yield last
    require(
        n == count(status["progress_events"]) and last == status["last_progress"],
        "progress log and final job status disagree",
    )
    trace.update(events=n, sha256=digest.hexdigest())


def job_trial(events, index, name, row):
    # Several solves (full, half or corrected) may share one attempt.
    # Keep the real Newton index, target and order for each sweep.
    sweeps = []
    for event in events:
        require(
            count(event["stage_index"]) == index and event["stage"] == name,
            "wrong progress stage",
        )
        kind = event["kind"]
        target = number(event["progress"])
        if kind in ("accepted", "rejected"):
            require(
                target == row["target"]
                and (kind == "accepted") == (row["tag"] == "ok")
                and event["reason"] == row["reason"]
                and event["newton_iteration"] == row["newton"]
                and event["relative_force_residual"]
                == (None if row["fromMessage"] else row["force"]),
                "progress verdict differs from result",
            )
            if row["tag"] in ("ok", "verification", "newton"):
                require(sweeps, "missing Newton history")
            if len(sweeps) == 1 and row["tag"] in ("ok", "verification", "newton"):
                require(sweeps[0]["target"] == row["target"], "wrong Newton endpoint")
                last = sweeps[-1]["steps"][-1]
                if row["force"] is not None:
                    require(last["force"] == row["force"], "final Newton force differs")
                if row["newton"] is not None:
                    require(
                        len(sweeps[0]["steps"]) == row["newton"] + 1,
                        "Newton count differs",
                    )
            return sweeps
        job_step(sweeps, event, row["start"], row["target"])
    raise ValueError("missing progress verdict")


def job_step(sweeps, event, start, end):
    """Append one Newton or linear event to a full or still open trial."""
    kind = event["kind"]
    target = number(event["progress"])
    iteration = count(event["newton_iteration"])
    if kind == "newton" and iteration == 0:
        require(start < target <= end, "Newton target outside trial")
        sweeps.append({"target": target, "steps": []})
    require(sweeps and sweeps[-1]["target"] == target, "missing Newton start")
    steps = sweeps[-1]["steps"]
    if kind == "newton":
        require(iteration == len(steps), "nonsequential Newton history")
        step = {
            "force": number(event["relative_force_residual"]),
            "partitions": count(event["maximum_material_partitions"]),
            "solves": [],
        }
        volume = event.get("relative_volume_residual")
        pressure = event.get("relative_pressure_residual")
        if volume is not None or pressure is not None:
            step.update(volume=number(volume), pressure=number(pressure))
        require(
            not steps or ("volume" in steps[-1]) == ("volume" in step),
            "inconsistent Newton residual fields",
        )
        restart = {
            "material_repartition_reset": "reset",
            "material_repartition_retain": "retain",
            "material_repartition_step": "step",
        }.get(event.get("reason"))
        if restart:
            require(
                steps
                and steps[-1]["solves"]
                and step["partitions"] >= steps[-1]["partitions"],
                "invalid material partition restart",
            )
            step["partitionRestart"] = restart
        steps.append(step)
    elif kind == "linear_solved":
        require(
            iteration + 1 == len(steps),
            "linear report without matching Newton step",
        )
        info = event["linear_solve"]
        steps[-1]["solves"].append(
            {
                "method": string(info["method"]),
                "iterations": count(info["iterations"]),
                "residual": number(info["true_relative_residual"]),
                "reason": event["reason"],
            }
        )
    else:
        raise ValueError("unexpected progress event")


def job_header(folder):
    """Read the immutable job binding and a single published status."""
    manifest = job_json((folder / "job.json").read_bytes())
    status = job_json((folder / "status.json").read_bytes())
    binding = manifest["binding"]
    raw = json.dumps(
        binding, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode()
    job = hashlib.sha256(raw).hexdigest()
    require(
        manifest["schema"] == "soil-fem-stages-job/1"
        and status["schema"] == "soil-fem-stages-job-status/1"
        and job == manifest["job_id"] == status["job_id"],
        "job binding or identifier differs",
    )
    return binding, status


def job_data(folder):
    """Bind the final artifact and its attempt ledger to the job progress stream."""
    binding, status = job_header(folder)
    job = status["job_id"]
    endings = {
        "succeeded": ("result.json", "complete"),
        "failed": ("incomplete.json", "incomplete"),
        "checkpointed": ("checkpoint.json", "checkpoint"),
    }
    require(
        status["state"] in endings,
        "a finished job with a result or checkpoint is required",
    )
    name, expected = endings[status["state"]]
    require(status["artifact"] == name, "missing or unexpected job artifact")
    data = result_data(folder / name)
    require(
        data["status"] == expected
        and data["sha256"] == status["artifact_sha256"]
        and data["provenance"] == binding["identity"],
        "job result differs from status or inputs",
    )
    trials = [
        (i, p["name"], r) for i, p in enumerate(data["phases"]) for r in p["trials"]
    ]
    inherited = 0
    if binding["parent_job_id"] is not None:
        require(
            re.fullmatch(r"[0-9a-f]{64}", binding["parent_job_id"]),
            "invalid parent identifier",
        )
        parent = result_data(folder / "inputs/checkpoint.json")
        require(
            parent["checkpointChecksumChecked"]
            and parent["status"] == "checkpoint"
            and parent["sha256"] == binding["files_sha256"]["inputs/checkpoint.json"]
            and parent["provenance"] == data["provenance"],
            "wrong parent checkpoint",
        )
        prefix = [
            (i, p["name"], r)
            for i, p in enumerate(parent["phases"])
            for r in p["trials"]
        ]
        inherited = len(prefix)
        require(prefix == trials[:inherited], "inherited trials differ from checkpoint")
    trace = {"id": job, "inherited": inherited}
    events = job_events(folder, status, trace)
    for i, stage, row in trials[inherited:]:
        start = next(events, None)
        require(
            start is not None
            and start["kind"] == "attempt_started"
            and count(start["stage_index"]) == i
            and start["stage"] == stage
            and number(start["progress"]) == row["target"],
            "missing or mismatched progress start",
        )
        row["sweeps"] = job_trial(events, i, stage, row)
        if "-mcc-stage-result/" in data["resultSchema"]:
            for sweep in row["sweeps"]:
                require(
                    all("volume" in s and "pressure" in s for s in sweep["steps"]),
                    "missing MCC volume or pressure residual",
                )
            if row["tag"] in ("ok", "verification"):
                final = row["sweeps"][-1]["steps"][-1]
                require(
                    max(final[k] for k in ("force", "volume", "pressure"))
                    <= data["phases"][i]["forceTolerance"],
                    "MCC residual exceeds acceptance limit",
                )
    require(next(events, None) is None, "extra progress after final attempt")
    data["job"] = trace
    return data


def export(source, output):
    require(
        output.suffix.lower() in {".json", ".html"}, "choose a new .html or .json file"
    )
    data = job_data(source) if source.is_dir() else result_data(source)
    if output.suffix.lower() == ".html":
        template = TEMPLATE.read_text(encoding="utf8")
        require(template.count("__ATTEMPTS__") == 1, "unexpected template")
        raw = json.dumps(
            data, separators=(",", ":"), ensure_ascii=True, allow_nan=False
        )
        content = template.replace(
            "__ATTEMPTS__",
            raw.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026"),
        )
    else:
        content = json.dumps(data, indent=2, allow_nan=False) + "\n"
    with output.open("x", encoding="utf8", newline="\n") as f:
        f.write(content)
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "result", type=Path, help="result, checkpoint, or finished stages job directory"
    )
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    try:
        data = export(args.result, args.output)
    except (
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        AttributeError,
        OverflowError,
        OSError,
        ijson.JSONError,
    ) as exc:
        print(f"Cannot extract stage diagnostics: {exc}", file=sys.stderr)
        return 2
    print(
        f"{data['status']}: {data['accepted']} accepted, {data['rejected']} rejected, {data['verification']} verification rejections"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
