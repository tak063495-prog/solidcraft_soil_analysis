"""Compare complete staged results, removing only measured run times and binary identity."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT / "interim/2026-12-04-griffiths-ilut-p6-02"))
from prepare import prepare


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def stable(data):
    if isinstance(data, dict):
        return {k: stable(v) for k, v in data.items() if k != "elapsed_seconds"}
    if isinstance(data, list):
        return [stable(v) for v in data]
    return data


def compare(path, solver, out, reference):
    examples = ROOT / "examples"
    names = [
        ("column", ["mc-column-mesh", "ground-mc-column", "stages-mc-column"]),
        (
            "geostatic",
            ["mc-column-mesh", "ground-geostatic-mc-column", "stages-geostatic-column"],
        ),
        (
            "wet",
            [
                "joint-water-column-tet10-mesh",
                "ground-joint-water-mc",
                "stages-joint-water-cycle",
            ],
        ),
    ]
    inputs = {key: [examples / (p + ".json") for p in row] for key, row in names}
    partial = ROOT / "interim/2026-12-12-joint-review/partial-face-rebirth"

    def triplet(p):
        return [p / (n + ".json") for n in ("mesh", "ground", "case")]

    inputs["partial"] = triplet(partial)
    for ilut in [False, True]:
        key = "slope48-" + ("ilut" if ilut else "ilu0")
        prepare(out / key, 5, ilut)
        inputs[key] = triplet(out / key)
    digest = sha(solver)
    results = {}
    for key, args in inputs.items():
        dest = out / (key + ".json")
        hashes = [sha(p) for p in args]
        start = time.perf_counter()
        subprocess.run([solver, "solve-stages", *args, dest], check=True)
        seconds = time.perf_counter() - start
        run = json.loads(dest.read_bytes())
        if (
            not run["complete"]
            or run["provenance"].pop("solver_binary_sha256") != digest
            or hashes != [sha(p) for p in args]
        ):
            raise ValueError("unfinished result or changed inputs")
        data = json.dumps(
            stable(run), separators=(",", ":"), sort_keys=True, allow_nan=False
        ).encode()
        attempts = run["attempts"] + (run.get("geostatic") or {}).get("attempts", [])
        accepted = sum(r["accepted"] for r in attempts)
        results[key] = dict(
            input_sha256=hashes,
            frames=len(run["frames"]),
            accepted=accepted,
            rejected=len(attempts) - accepted,
            stable_sha256=hashlib.sha256(data).hexdigest(),
            seconds=seconds,
            raw_sha256=sha(dest),
        )
        print(key, accepted, len(attempts) - accepted, round(seconds, 2), flush=True)
    if sha(solver) != digest:
        raise ValueError("solver changed")
    if reference:
        source = json.loads(reference.read_bytes())
        if (
            source["cases"].keys() != results.keys()
            or source["solver_sha256"] == digest
        ):
            raise ValueError("expected complete results from two distinct executables")
        for k, v in results.items():
            for field in (
                "input_sha256",
                "frames",
                "accepted",
                "rejected",
                "stable_sha256",
            ):
                if v[field] != source["cases"][k][field]:
                    raise ValueError(k + " " + field + " differs")
    with path.open("x", encoding="utf-8", newline="\n") as f:
        print(
            json.dumps(
                dict(
                    solver_sha256=digest,
                    cases=results,
                    matched_reference_sha256=sha(reference) if reference else None,
                ),
                indent=2,
                allow_nan=False,
            ),
            file=f,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--reference", type=Path)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    compare(args.out / "summary.json", args.solver.resolve(), args.out, args.reference)
