"""Inspect the published prefix of an active staged job without stopping it."""

import argparse
import hashlib
import json
import os
import re
import tempfile
import time
from datetime import datetime
from pathlib import Path

if __package__:
    from . import export_stage_diagnostics as diag
else:
    import export_stage_diagnostics as diag

count, number, require = diag.count, diag.number, diag.require
TERMINAL = {"succeeded", "failed", "checkpointed"}
TEMPLATE = Path(__file__).with_name("stage_progress.html")


def polish_used(info, tolerance):
    """Count only solver-reported, accepted corrections on completed solves."""
    p = info["coordinate_polish"]
    require(isinstance(p, dict), "invalid coordinate correction report")
    step = count(p["iteration"])
    updates = p["updates"]
    before, after, first, last = (
        number(p[key])
        for key in (
            "original_residual",
            "trial_residual",
            "compensated_before",
            "compensated_after",
        )
    )
    require(
        isinstance(updates, list)
        and len(updates) == 4
        and all(count(v) <= count(info["dimension"]) for v in updates)
        and 0 < step <= count(info["iterations"])
        and before > tolerance
        and p["used"]
        is (after < before and last < first and max(after, last) <= tolerance)
        and p["used"] is (step == info["iterations"]),
        "inconsistent coordinate correction",
    )
    return p["used"]


def rows(events, resumed, *, compensate_after=None, polish_tolerance=None):
    """A new job's first parent may be inherited and absent from its event stream."""
    stage = None
    active = None
    accepted = None if resumed else 0.0
    trials = []
    for seq, event in enumerate(events, 1):
        key = (count(event["stage_index"]), diag.string(event["stage"]))
        kind = event["kind"]
        target = number(event["progress"], positive=True)
        require(target <= 1, "invalid target")
        if kind == "attempt_started":
            require(active is None, "interrupted trial")
            if stage is not None and stage != key:
                require(
                    key[0] > stage[0] and accepted == 1, "unexpected stage transition"
                )
                accepted = 0.0
            stage = key
            require(accepted is None or target > accepted, "non-increasing attempt")
            active = {
                "first": seq,
                "stageIndex": key[0],
                "stage": key[1],
                "start": accepted,
                "target": target,
                "tag": "open",
                "reason": None,
                "force": None,
                "iteration": None,
                "sweeps": [],
                "linearIterations": 0,
                "completedSolves": 0,
                "ilutSwitches": 0,
                "linearSeconds": 0.0,
                "last": seq,
            }
            if compensate_after is not None:
                active["compensatedSolves"] = 0
            if polish_tolerance is not None:
                active.update(polishAttempts=0, polishUsed=0)
            trials.append(active)
            continue
        require(active is not None and key == stage, "event outside its trial")
        active["last"] = seq
        if kind in ("accepted", "rejected"):
            reason = diag.string(event["reason"])
            ok = kind == "accepted"
            require(
                target == active["target"] and ok == (reason == diag.OK),
                "inconsistent trial decision",
            )
            iteration = event["newton_iteration"]
            residual = event["relative_force_residual"]
            if iteration is not None:
                count(iteration)
            if residual is not None:
                number(residual)
            active.update(
                tag="ok" if ok else diag.classify(reason),
                reason=reason,
                force=residual,
                iteration=iteration,
            )
            if active["tag"] == "gmres":
                active["failedLinear"] = diag.gmres_limit(reason)
            if ok:
                accepted = target
            active = None
            continue
        diag.job_step(active["sweeps"], event, accepted or 0.0, active["target"])
        if kind == "newton":
            active.update(
                force=event["relative_force_residual"],
                iteration=event["newton_iteration"],
            )
        else:
            info = event["linear_solve"]
            active["completedSolves"] += 1
            # A rejected trial may contain completed solves. Do not infer
            # the preconditioner of a failed solve from its iteration count.
            # The mixed solver appends its ordering and gauge to this name.
            method = info["method"]
            compensated = (
                compensate_after is not None
                and method.startswith("csr_gmres_")
                and count(info["restarts"]) >= compensate_after
            )
            if compensated:
                active["compensatedSolves"] += 1
            if (
                polish_tolerance is not None
                and info.get("coordinate_polish") is not None
            ):
                require(compensated, "coordinate correction before compensation")
                active["polishAttempts"] += 1
                active["polishUsed"] += int(polish_used(info, polish_tolerance))
            if method == "csr_gmres_ilu0_then_ilut" or method.startswith(
                "csr_gmres_ilu0_then_ilut_"
            ):
                active["ilutSwitches"] += 1
            active["linearIterations"] += count(info["iterations"])
            active["linearSeconds"] += number(info["elapsed_seconds"])
    return trials


def linear_totals(trials):
    """Keep completed-solve counts and timings separate from limit failures."""
    completed = sum(r["linearIterations"] for r in trials)
    failures = [r.get("failedLinear") for r in trials if r["tag"] == "gmres"]
    failed = sum(item["iterations"] for item in failures if item is not None)
    return {
        "linearIterations": completed,
        "completedSolves": sum(r.get("completedSolves", 0) for r in trials),
        "ilutSwitches": sum(r.get("ilutSwitches", 0) for r in trials),
        **(
            {"compensatedSolves": sum(r["compensatedSolves"] for r in trials)}
            if trials and "compensatedSolves" in trials[0]
            else {}
        ),
        **(
            {
                key: sum(r[key] for r in trials)
                for key in ("polishAttempts", "polishUsed")
            }
            if trials and "polishAttempts" in trials[0]
            else {}
        ),
        "linearSeconds": sum(r["linearSeconds"] for r in trials),
        "gmresLimitCount": len(failures),
        "gmresLimitUnknown": failures.count(None),
        "gmresLimitIterations": failed,
        "reportedIterations": completed + failed,
    }


def retries(trials):
    """Index consecutive attempts from a known, unchanged committed point.

    Numbers are one-based, like the viewer's links. Never join two stages or
    guess the first inherited position from the target of a resumed job.
    """
    groups = []
    first = 0
    for i, trial in enumerate(trials):
        if trial["start"] is None:
            first = i + 1
            continue
        if i > first and any(
            trial[k] != trials[first][k] for k in ("stageIndex", "stage", "start")
        ):
            first = i
        if trial["tag"] in ("ok", "open") or i == len(trials) - 1:
            if i > first:
                groups.append(
                    {
                        "first": first + 1,
                        "last": i + 1,
                        **linear_totals(trials[first : i + 1]),
                    }
                )
            first = i + 1
    return groups


def pointer(folder):
    try:
        return (folder / "recovery.json").read_bytes()
    except FileNotFoundError:
        return None


def recovery(folder, raw, job, interval, accepted, verify):
    if raw is None:
        return None
    record = diag.job_json(raw)
    generation = count(record["generation"])
    require(
        interval is not None
        and generation > 0
        and record["schema"] == "soil-fem-stages-recovery/1"
        and record["job_id"] == job
        and record["checkpoint"] == f"recovery-checkpoint-{generation % 2}.json"
        and all(
            re.fullmatch("[0-9a-f]{64}", record[k])
            for k in ("checkpoint_sha256", "run_sha256")
        ),
        "invalid recovery pointer",
    )
    index = generation * interval
    require(index <= len(accepted), "recovery ahead of accepted history")
    path = folder / record["checkpoint"]
    require(path.is_file() and not path.is_symlink(), "missing recovery slot")
    if verify:
        with path.open("rb") as f:
            require(
                hashlib.file_digest(f, "sha256").hexdigest()
                == record["checkpoint_sha256"],
                "recovery checksum mismatch",
            )
    saved = accepted[index - 1]
    return {
        "generation": generation,
        "accepted": index,
        "stage": saved["stage"],
        "stageIndex": saved["stageIndex"],
        "progress": saved["target"],
        "digest": record["checkpoint_sha256"],
        "verified": verify,
    }


def limits(folder, binding):
    def checked(name):
        raw = (folder / name).read_bytes()
        require(
            hashlib.sha256(raw).hexdigest() == binding["files_sha256"][name],
            "changed input: " + name,
        )
        return diag.job_json(raw)

    init = checked("inputs/ground.json")["initialization"]
    settings = checked("inputs/case.json")["settings"]
    force = number(settings["relative_force_tolerance"], positive=True)
    solver = settings.get("linear_solver") or {}
    gmres = None
    if solver.get("method") == "sparse_gmres_ilu0" and solver.get("options"):
        options = solver["options"]
        gmres = {
            "restart": count(options["restart"]),
            "maxIterations": count(options["maximum_iterations"]),
            "tolerance": number(settings["relative_linear_tolerance"], positive=True),
        }
        if options.get("ilut_after_restarts") is not None:
            after = count(options["ilut_after_restarts"])
            iteration = after * gmres["restart"]
            require(
                isinstance(options.get("ilut"), dict)
                and 0 < iteration < gmres["maxIterations"],
                "invalid ILUT switch",
            )
            gmres["switchAfterIterations"] = iteration
        if options.get("compensate_after_restarts") is not None:
            after = count(options["compensate_after_restarts"])
            require(
                0 < after * gmres["restart"] < gmres["maxIterations"],
                "invalid restart compensation",
            )
            gmres["compensateAfterRestarts"] = after
        if "coordinate_polish" in options:
            require(
                type(options["coordinate_polish"]) is bool
                and (
                    not options["coordinate_polish"]
                    or "compensateAfterRestarts" in gmres
                ),
                "invalid coordinate correction settings",
            )
            if options["coordinate_polish"]:
                gmres["coordinatePolish"] = True
    return {
        "force": force,
        "geostatic": min(
            force, number(init["relative_equilibrium_tolerance"], positive=True)
        ),
        "maxNewton": count(settings["maximum_newton_iterations"]),
        "gmres": gmres,
        "minimumIncrement": number(settings["minimum_increment"], positive=True),
    }


def snapshot(folder, *, verify=False):
    # The solver publishes each acceptance before it replaces the recovery
    # pointer. Read the pointer first, then status. Retry if a slot rotated.
    for _ in range(4):
        raw = pointer(folder)
        binding, status = diag.job_header(folder)
        tolerance = limits(folder, binding)
        job = status["job_id"]
        state = status["state"]
        require(state in TERMINAL | {"running", "prepared"}, "unknown job state")
        if state == "prepared":
            require(
                count(status["progress_events"]) == 0, "unexpected prepared history"
            )
        interval = binding.get("checkpoint_interval")
        if interval is not None:
            require(1 <= count(interval) <= 4096, "invalid checkpoint interval")
        parent = binding["parent_job_id"]
        require(
            parent is None or re.fullmatch(r"[a-f0-9]{64}", parent),
            "invalid parent job",
        )
        trace = {}
        events = diag.job_events(
            folder, status, trace, published_prefix=state not in TERMINAL
        )
        after = (tolerance.get("gmres") or {}).get("compensateAfterRestarts")
        gmres = tolerance.get("gmres") or {}
        trials = rows(
            events,
            parent is not None,
            compensate_after=after,
            polish_tolerance=gmres["tolerance"]
            if gmres.get("coordinatePolish")
            else None,
        )
        accepted = [r for r in trials if r["tag"] == "ok"]
        pending = bool(trials and trials[-1]["tag"] == "open")
        require(
            not pending or state not in ("checkpointed", "succeeded"),
            "open trial at successful termination",
        )
        try:
            saved = recovery(folder, raw, job, interval, accepted, verify)
        except (ValueError, OSError):
            if pointer(folder) != raw:
                continue
            raise
        if pointer(folder) != raw:
            continue
        return {
            "schema": "soil-fem-stage-progress-view/1",
            "job": job,
            "parent": parent,
            "observed": datetime.now().astimezone().isoformat(timespec="seconds"),
            "state": state,
            "stopRequested": status["stop_requested"],
            "failure": status["reason"],
            "limits": tolerance,
            "trace": trace,
            "interval": interval,
            "recovery": saved,
            "accepted": len(accepted),
            "rejected": len(trials) - len(accepted) - int(pending),
            "verification": sum(r["tag"] == "verification" for r in trials),
            "newtonLimitCount": sum(r["tag"] == "newton" for r in trials),
            "retryGroups": retries(trials),
            **linear_totals(trials),
            "trials": trials,
        }
    raise ValueError("recovery rotated during inspection, retry later")


def render(data, refresh=0):
    template = TEMPLATE.read_text(encoding="utf8")
    require(
        template.count("__PROGRESS__") == template.count("__REFRESH__") == 1,
        "invalid HTML template",
    )
    directive = ""
    if refresh and data["state"] not in TERMINAL:
        require(type(refresh) is int and 2 <= refresh <= 3600, "invalid refresh")
        directive = f'<meta http-equiv="refresh" content="{refresh}">'
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return (
        template.replace("__REFRESH__", directive)
        .replace("__PROGRESS__", payload.replace("<", "\\u003c"))
        .encode()
    )


def publish(path, content, prior):
    if prior is None:
        with path.open("xb") as f:
            f.write(content)
    else:
        require(
            not path.is_symlink() and path.read_bytes() == prior,
            "viewer was changed outside this process",
        )
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
            tmp = Path(f.name)
            try:
                f.write(content)
                f.close()
                os.replace(tmp, path)
            finally:
                tmp.unlink(missing_ok=True)
    return content


def describe(data):
    last = data["trials"][-1] if data["trials"] else None
    ok = next((r for r in reversed(data["trials"]) if r["tag"] == "ok"), None)
    pos = "-" if not ok else f"{ok['stage']}@{ok['target']:.10g}"
    target = "-" if not last else f"{last['stage']}@{last['target']:.10g} {last['tag']}"
    saved = data["recovery"]
    failed = ""
    if data.get("newtonLimitCount"):
        failed = f" | Newton limits={data['newtonLimitCount']}"
    if data.get("gmresLimitCount"):
        failed += (
            f" | GMRES limits={data['gmresLimitCount']} "
            f"(unparsed={data['gmresLimitUnknown']}) "
            f"| reported linear iterations={data['reportedIterations']} "
            f"(completed={data['linearIterations']}, limits={data['gmresLimitIterations']})"
        )
    if (data["limits"].get("gmres") or {}).get("compensateAfterRestarts"):
        failed += (
            f" | compensated restarts used in {data.get('compensatedSolves', 0)}/"
            f"{data['completedSolves']} completed solves"
        )
    if (data["limits"].get("gmres") or {}).get("coordinatePolish"):
        failed += (
            f" | coordinate corrections used={data.get('polishUsed', 0)}/"
            f"{data.get('polishAttempts', 0)} attempted in completed solves"
        )
    if (data["limits"].get("gmres") or {}).get("switchAfterIterations"):
        failed += (
            f" | ILUT switches={data['ilutSwitches']}/{data['completedSolves']} "
            "completed solves"
        )
    return (
        f"{data['state']} | events={data['trace']['events']} | accepted={data['accepted']} "
        f"rejected={data['rejected']} | last accepted={pos} | latest trial={target} | "
        f"saved after={saved['accepted'] if saved else '-'}{failed}"
    )


def monitor(folder, output, watch, verify):
    if output:
        require(
            output.suffix.lower() in {".html", ".json"}, "use a new .html or .json file"
        )
        require(
            not output.resolve().is_relative_to(folder.resolve()),
            "write outside the job",
        )
        require(not output.exists() and not output.is_symlink(), "output exists")
    previous = None
    last = None
    data = None
    try:
        while True:
            fresh = snapshot(folder, verify=verify)
            if data:
                require(
                    data["job"] == fresh["job"]
                    and data["trace"]["events"] <= fresh["trace"]["events"],
                    "job changed or rewound",
                )
            data = fresh
            summary = describe(data)
            if last != summary:
                print(summary, flush=True)
                last = summary
            if output:
                content = (
                    render(data, watch)
                    if output.suffix.lower() == ".html"
                    else (
                        json.dumps(data, allow_nan=False, ensure_ascii=False, indent=2)
                        + "\n"
                    ).encode()
                )
                previous = publish(output, content, previous)
            if not watch or data["state"] in TERMINAL:
                return data
            time.sleep(watch)
    except KeyboardInterrupt:
        if previous is not None and output.suffix.lower() == ".html":
            publish(output, render(data), previous)
        return data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument(
        "output", nargs="?", type=Path, help="a new .html or .json file outside the job"
    )
    cli.add_argument(
        "--watch",
        type=int,
        metavar="SECONDS",
        help="refresh every 2..3600 seconds until terminal status or Ctrl+C",
    )
    cli.add_argument(
        "--verify-recovery",
        action="store_true",
        help="stream the latest automatic checkpoint and verify its SHA-256",
    )
    args = cli.parse_args()
    if args.watch is not None and not 2 <= args.watch <= 3600:
        cli.error("invalid refresh interval")
    try:
        monitor(args.job, args.output, args.watch or 0, args.verify_recovery)
    except (ValueError, OSError, KeyError, TypeError, OverflowError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
