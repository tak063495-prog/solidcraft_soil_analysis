"""Compare WetRefined as shipped with the retained uninterrupted CLI run."""

import argparse
import sys
from pathlib import Path

from boundary_cli import deterministic, signature, verify_cycle, verify_trials
from uniform import HERE, ROOT, read, require, save, sha

sys.path.insert(0, str(ROOT / "scripts"))
import stage_report
import stage_review


def compare(before, after):
    # The CLI embeds the producer hash in every result. Require identical
    # numerical output, solver version, inputs and full histories.
    require(set(before) == set(after), "different result fields")

    def omit_binary(value):
        without = dict(value)
        identity = dict(value["provenance"])
        del identity["solver_binary_sha256"]
        without["provenance"] = identity
        return without

    original = signature(omit_binary(before))
    require(original == signature(omit_binary(after)), "changed numerical history")
    return original


def audit(reference, job):
    source = HERE / "boundary-cli-restart.json"
    pinned = read(source)
    original = reference / "whole.json"
    require(sha(original) == pinned["files"]["whole.json"], "unidentified control")
    before = deterministic(original.read_bytes())
    require(
        signature(before) == pinned["replayed_run_without_elapsed_seconds_sha256"]
        and before["provenance"]["solver_binary_sha256"] == pinned["solver_sha256"],
        "invalid control",
    )
    solver = job / stage_review.SOLVER
    stage_review.assemble(job, check=True, solver=solver)
    frames, pages = stage_report.generate(job, job / "report.html", check=True)
    data = job / stage_review.RESULT
    after = deterministic(data.read_bytes())
    require(
        frames == len(after["frames"]) == pinned["frames"]
        and after["complete"]
        and after["provenance"]["solver_binary_sha256"] == sha(solver)
        and verify_trials(after) == pinned["stage_counts"]
        and verify_cycle(after) == pinned["endpoint_status_at_all_32_points"]
        and read(job / "stages.json") == read(HERE / "boundary-cli-case.json"),
        "wrong production run",
    )
    return {
        "reference_sha256": sha(source),
        "solver_sha256": sha(solver),
        "result_sha256": sha(data),
        "review_sha256": sha(job / stage_review.MANIFEST),
        "report_sha256": sha(job / "report.html"),
        "frames": frames,
        "pages": pages,
        "matched_history_without_timing_and_binary_sha256": compare(before, after),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("job", type=Path)
    cli.add_argument("result", type=Path)
    a = cli.parse_args()
    save(a.result, audit(a.reference.resolve(), a.job.resolve()))
