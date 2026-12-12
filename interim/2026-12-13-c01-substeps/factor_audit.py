"""Pair changed histories with the same reduced excursion and the old event rule."""

import argparse
from pathlib import Path

from assess import audit_case, score
from current_audit import compare
from factors import MODES, confirm
from roots_audit import audit_trace
from transfer import LEVELS, folder, original, transfer_case
from transfer_pair import confirm as confirm_baseline
from uniform import HERE, read, require, save, sha


def audit(candidate, base, work, mode):
    require(mode in (*MODES, "both"), "invalid factors")
    build = confirm_baseline(candidate, base)
    old = read(base / "baseline.json")
    require(build == old["build"], "changed baseline")
    paired = read(candidate / "transfer.json")
    require(
        sha(candidate / "transfer.json") == sha(HERE / "transfer.json"),
        "different candidate",
    )
    both = mode == "both"
    if both:
        require(work == candidate, "use the retained candidate")
    else:
        variant = confirm(candidate, work, mode)
    levels = {}
    histories = []
    changes = {}
    for n in LEVELS:
        path = folder(work, n)
        previous = folder(base, n)
        control = old["levels"][str(n)]
        current, history = audit_case(
            path, n, transfer_case(n), original("original", n)
        )
        for key in ("source_sha256", "input_sha256"):
            require(
                current[key] == control[key] == paired["levels"][str(n)][key],
                "unpaired " + key,
            )
        current["closing_audit"] = audit_trace(
            path,
            current["trace_sha256"],
            one_sided=mode != "distance",
            narrow=mode != "slope",
        )
        levels[str(n)] = current
        histories.append(history)
        changes[str(n)] = compare(previous, path, control, current)
        if both:
            changes[str(n)]["reference_closings"] = audit_trace(
                previous, control["trace_sha256"], one_sided=False, narrow=False
            )
    study = {"levels": levels, **score(histories)}
    result = {
        "mode": mode,
        "baseline_sha256": sha(base / "baseline.json"),
        "candidate_sha256": sha(candidate / "transfer.json"),
        "changes": changes,
    }
    if both:
        for k, v in study.items():
            require(v == paired[k], "changed candidate " + k)
    else:
        result.update(build=variant, study=study)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("candidate", type=Path)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("mode", choices=(*MODES, "both"))
    args = cli.parse_args()
    summary = audit(
        args.candidate.resolve(), args.base.resolve(), args.work.resolve(), args.mode
    )
    save(args.work / "paired-changes.json", summary)
    if "study" in summary:
        print(
            args.mode,
            summary["study"]["meets_on_prefix"],
            summary["study"]["finite_three_level_gate"],
        )
