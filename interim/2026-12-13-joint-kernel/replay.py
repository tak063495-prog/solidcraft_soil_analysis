"""Resolve four wet endpoint regressions with the revised contact law."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENDPOINTS = HERE.with_name("2026-12-13-stage-endpoints")
sys.path.insert(0, str(ENDPOINTS))
from verify import CASES, run_one, validate, check, sha, load, stable, require, write


def audit(solver, work):
    prior = ENDPOINTS / "comparison.json"
    reference = load(prior)
    fingerprint = sha(solver)
    work.mkdir(parents=True)
    results = {}
    for name, count in CASES.items():
        expected = reference["cases"][name]
        print(name, flush=True)
        raw = run_one(name, solver, work / name, None)
        data = load(raw)
        require(not validate(name, data, solver), "wrong endpoint")
        digest = stable(data)
        require(
            digest == expected["corrected_stable_sha256"],
            "different trajectory: " + name,
        )
        require(len(data["attempts"]) == count == expected["attempts"], "trial count")
        audit_result = check(raw.parent, solver)
        require(
            audit_result["passed"] and audit_result["control_sha256"] == sha(raw),
            "audit result",
        )
        require(
            len(audit_result["checked_frames"]) == expected["audited_frames"],
            "missing frame",
        )
        require(
            {k: audit_result[k] for k in expected["audit"]} == expected["audit"],
            "force or export drift",
        )
        require(fingerprint == sha(solver), "changed binary")
        results[name] = dict(
            stable_sha256=digest,
            raw_sha256=sha(raw),
            audited_frames=len(audit_result["checked_frames"]),
            attempts=count,
        )
    return dict(binary_sha256=fingerprint, prior_sha256=sha(prior), cases=results)


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    report = audit(args.solver.resolve(), args.work)
    write(args.work / "endpoint-results.json", report)
    print("Verified", sum(v["attempts"] for v in report["cases"].values()), "trials")
