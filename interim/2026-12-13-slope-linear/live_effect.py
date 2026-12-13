"""Compare the retained r300 paths after delayed ILUT first affects a solve."""

import argparse
import hashlib
import json
from pathlib import Path

from compare import canonical, require
from live_prefix import compare, prefix
from recheck_audit import write


def metrics(rows, enabled):
    solves = []
    for row in rows:
        info = row["linear_solve"]
        if row["kind"] == "accepted":
            require(
                0 <= row["relative_force_residual"] <= 1e-8
                and row["newton_iteration"] <= 35,
                "acceptance outside tolerance",
            )
        if row["kind"] == "rejected":
            require(
                "line search failed" in row["reason"]
                or "Newton iteration limit" in row["reason"],
                "unexpected stop",
            )
        if row["kind"] != "linear_solved":
            require(info is None, "misplaced solve")
            continue
        n = info["iterations"]
        require(
            type(n) is int
            and 0 < n <= 3000
            and info["restarts"] == (n - 1) // 300
            and info["method"]
            == ("csr_gmres_ilu0_then_ilut" if enabled and n > 900 else "csr_gmres_ilu0")
            and info["dimension"] == 19320
            and info["stored_nonzeros"] == 861944
            and 0 <= info["true_relative_residual"] <= 1e-10,
            "different solver schedule or residual",
        )
        solves.append(info)
    return {
        "solves": len(solves),
        "iterations": sum(v["iterations"] for v in solves),
        "switches": sum(v["method"].endswith("then_ilut") for v in solves),
        "max_workspace_bytes": max(v["workspace_storage_bytes"] for v in solves),
        "max_true_residual": max(v["true_relative_residual"] for v in solves),
        "trace_sha256": hashlib.sha256(canonical(rows)).hexdigest(),
    }


def analyze(a, b):
    require(
        len(a) == len(b) == 2180
        and all(
            all(
                x[k] == y[k]
                for k in ("kind", "stage_index", "progress", "newton_iteration")
            )
            for x, y in zip(a, b)
        ),
        "different event sequence",
    )
    require(
        a[:2028] == b[:2028]
        and a[2028] != b[2028]
        and b[2028]["kind"] == "linear_solved"
        and b[2028]["linear_solve"]["method"] == "csr_gmres_ilu0_then_ilut"
        and b[2028]["progress"] == 4000 / 4096
        and b[2028]["newton_iteration"] == 15
        and a[2062:2132] == b[2062:2132]
        and a[2132] != b[2132],
        "different onset or rollback",
    )
    require(
        sum(r["kind"] == "accepted" for r in a) == 149
        and sum(r["kind"] == "rejected" for r in a) == 4,
        "unexpected outcomes",
    )
    boundary = 1996
    attempts = []
    for stop, target, verdict in [
        (2062, 4000, "rejected"),
        (2103, 3992, "accepted"),
        (2128, 4000, "accepted"),
        (2153, 4008, "accepted"),
        (2180, 4016, "accepted"),
    ]:
        r = a[boundary:stop]
        s = b[boundary:stop]
        require(
            r[0]["kind"] == "attempt_started"
            and r[-1]["kind"] == verdict
            and all(row["progress"] == target / 4096 for row in r),
            "wrong load or verdict",
        )
        attempts.append(
            {
                "target": target / 4096,
                "verdict": verdict,
                "equal_events": r == s,
                "baseline": metrics(r, False),
                "live": metrics(s, True),
                "terminal_force": [
                    r[-1]["relative_force_residual"],
                    s[-1]["relative_force_residual"],
                ],
            }
        )
        boundary = stop
    return {
        "matching_first_events": 2028,
        "first_changed_event": 2029,
        "first_changed_newton": 15,
        "baseline": metrics(a, False),
        "live": metrics(b, True),
        "attempts": attempts,
    }


def audit(old, live, output, verify):
    common = compare(old, live, 145, no_switch=True)
    job1, _, a = prefix(old, "retain", 149)
    job2, _, b = prefix(live, "switch-live", 149)
    require(
        common["original"] == job1
        and common["live"] == job2
        and common["events"] == 1996,
        "job changed",
    )
    summary = {"common": common, **analyze(a, b)}
    if not verify:
        output.mkdir()
    for label, rows in (("baseline", a), ("live", b)):
        write(
            output / (label + ".jsonl.gz"),
            b"".join(canonical(r) + b"\n" for r in rows[common["events"] :]),
            verify,
        )
    write(
        output / "summary.json",
        (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    print(summary["baseline"], summary["live"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("old", "live", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.old, args.live, args.output, args.check)
