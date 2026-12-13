"""Bind each one-step state to the complete published trial at the same load."""

import argparse
import hashlib
import json
from pathlib import Path

from align import GENERATIONS, validate
from compare import canonical, events, load, require
from experiment import replay
from parent_audit import untimed
from parent_probe import controls

# Event sequence numbers in the live h9 job, inclusive.
CUTS = {5: (752, 772), 33: (4986, 5004)}
UNTIMED = {
    5: "621ee3654a3b9e8cc060df3fd22b18e6e32cd650865df2c7b4ec5a5ede3af62b",
    33: "1cbf2b5b46b1f8b9671dda20bab987546da0c3436696bd7c807f56e7d087d678",
}


def target(n):
    require(n in GENERATIONS, "unplanned generation")
    return (456 + 8 * n) / 1024


def read_events(path, job, cut):
    first, last = cut
    out = []
    with path.open("rb") as f:
        for seq in range(1, last + 1):
            raw = f.readline()
            require(raw.endswith(b"\n"), "missing published trial")
            if seq < first:
                continue
            event = json.loads(raw)
            require(
                event["schema"] == "soil-fem-stages-job-progress/1"
                and event["sequence"] == seq
                and event["job_id"] == job["job_id"],
                "different published trial",
            )
            out.append(event["progress"])
    return out


def check(n, history, trace):
    expected = target(n)
    require(
        history[0]["kind"] == "attempt_started"
        and history[-1]["kind"] == "accepted"
        and all(
            x["stage_index"] == 0
            and x["stage"] == "geostatic_equilibration"
            and x["progress"] == expected
            for x in history
        ),
        "different load or decision",
    )
    original = untimed(history)
    require(canonical(original) == canonical(untimed(trace)), "different solver trace")
    linear = [r["linear_solve"] for r in original if r["kind"] == "linear_solved"]
    require(
        len(linear) == original[-1]["newton_iteration"]
        and linear
        and all(0 <= s["true_relative_residual"] <= 1e-10 for s in linear)
        and 0 <= original[-1]["relative_force_residual"] <= 1e-8,
        "inconsistent convergence",
    )
    return {
        "events": len(original),
        "untimed_sha256": hashlib.sha256(canonical(original)).hexdigest(),
        "newton": len(linear),
        "linear": sum(s["iterations"] for s in linear),
        "force": original[-1]["relative_force_residual"],
    }


def verify(work, live, n):
    rec, build = validate(work, n)
    job, _ = controls()
    require(load(live / "job.json") == job, "different h9 job")
    history = read_events(live / "progress.jsonl", job, CUTS[n])
    folder = work / str(n)
    path = folder / "trial.jsonl"
    first, *trace, last = events(path)
    stats = check(n, history, trace)
    require(stats["untimed_sha256"] == UNTIMED[n], "changed original event history")
    digest = replay.sha(folder / "state.json")
    require(
        first["kind"] == "parent"
        and first["generation"] == n
        and first["binary"] == build["binary"]
        and first["input"] == rec["checkpoint_sha256"]
        and last
        == {
            "kind": "sample",
            "progress": target(n),
            "state": digest,
            "newton": stats["newton"],
            "force": stats["force"],
        },
        "wrong probe sample",
    )
    return {
        "job_id": job["job_id"],
        "binary_sha256": build["binary"],
        "parent_sha256": rec["checkpoint_sha256"],
        "generation": n,
        "state_sha256": digest,
        "trial_sha256": replay.sha(path),
        "progress": target(n),
        "sequences": list(CUTS[n]),
        **stats,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    cli.add_argument("generation", type=int, choices=GENERATIONS)
    args = cli.parse_args()
    print(verify(args.work.resolve(), args.job.resolve(), args.generation))
