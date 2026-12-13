"""Double the local integration floor only while the open interface recloses."""

import argparse
from pathlib import Path

from assess import STAGES, audit_case, score
from boundary_audit import contrast
from boundary_options import folder, options, verify
from boundary_reaction import CANDIDATE
from reload_pair_audit import stage_verdict
from roots_audit import audit_trace
from uniform import LEVELS, original, read, require, run_case, save, sha


def changed(n):
    case = options(n, reduced=True)
    config = case["settings"]["boundary_refinements"]
    floor = case["joint_system"]["global_step_control"]["path_error"][
        "minimum_contact_substeps"
    ]
    require(
        set(config) == {"open", "reload"}
        and floor == n // 32
        and case["stages"][2]["name"] == "recontact",
        "unexpected earlier path",
    )
    config["recontact"] = {"minimum_contact_substeps": 2 * floor}
    return case


def destination(work, n):
    return work / f"recontact-floor-{n}"


def check(work):
    build = verify(work)
    prior = read(CANDIDATE)
    require(
        build["driver_sha256"] == prior["control"]["driver_sha256"]
        and prior["verdict"]["complete"],
        "wrong comparison",
    )
    for n in LEVELS:
        p = folder(work, n, True) / "input.json"
        require(
            read(p) == options(n, reduced=True)
            and sha(p) == prior["levels"][str(n)]["input_sha256"],
            "wrong source input",
        )
    return prior


def same_prefix(change, first="recontact"):
    for name in STAGES[: STAGES.index(first)]:
        require(
            change["trials"][name]["first_different_trial"] is None,
            "changed earlier trials",
        )
        if change["changed_fields_by_stage"] is not None:
            require(
                all(
                    name not in stages
                    for stages in change["changed_fields_by_stage"].values()
                ),
                "changed earlier field",
            )


def compare_trial(work, baseline, previous, build_input, path_for, first, driver):
    prior = read(baseline)
    result = {
        "baseline_sha256": sha(baseline),
        "driver_sha256": driver,
        "levels": {},
        "comparisons": {},
    }
    histories = []
    for n in LEVELS:
        k = str(n)
        path = path_for(work, n)
        entry, h = audit_case(path, n, build_input(n), original("original", n))
        entry["closing_audit"] = audit_trace(path, entry["trace_sha256"])
        changes = contrast(previous(work, n), prior["levels"][k], path, entry, h)
        same_prefix(changes, first)
        histories.append(h)
        result["levels"][k] = entry
        result["comparisons"][k] = changes
    result.update(score(histories))
    result["verdict"] = stage_verdict(result)
    return result


def audit(work):
    prior = check(work)
    result = compare_trial(
        work,
        CANDIDATE,
        lambda w, n: folder(w, n, True),
        changed,
        destination,
        "recontact",
        prior["control"]["driver_sha256"],
    )
    require(prior == check(work), "changed comparison")
    return result


def checked_trial(work, report):
    prior = check(work)
    trial = read(report)
    require(
        trial["baseline_sha256"] == sha(CANDIDATE)
        and trial["driver_sha256"] == prior["control"]["driver_sha256"]
        and trial["verdict"] == stage_verdict(trial)
        and trial["verdict"]["complete"],
        "wrong recontact trial",
    )
    for n in LEVELS:
        key = str(n)
        path = destination(work, n) / "input.json"
        require(
            read(path) == changed(n)
            and sha(path) == trial["levels"][key]["input_sha256"],
            "wrong recontact input",
        )
        same_prefix(trial["comparisons"][key])
    return trial


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    what = cli.add_mutually_exclusive_group(required=True)
    what.add_argument("--level", type=int, choices=LEVELS)
    what.add_argument("--audit", type=Path)
    a = cli.parse_args()
    root = a.work.resolve()
    if a.level:
        check(root)
        dest = destination(root, a.level)
        run_case(root, dest, changed(a.level))
        check(root)
        print(a.level, read(dest / "result.json")["complete"], flush=True)
    else:
        report = audit(root)
        save(a.audit, report)
        print(report["verdict"])
