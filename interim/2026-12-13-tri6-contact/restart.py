"""Verify accepted-step restart and quadrature mismatch handling on archived Tri6 runs."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def without_clock(value):
    if isinstance(value, dict):
        return {k: without_clock(v) for k, v in value.items() if k != "elapsed_seconds"}
    if isinstance(value, list):
        return [without_clock(x) for x in value]
    return value


def canonical(data):
    return json.dumps(
        without_clock(data), sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()


def attempts(run):
    initial = (run.get("geostatic") or {}).get("attempts", [])
    return initial + run["attempts"]


def location(full, stage):
    count = 0
    for a in attempts(full):
        if a["accepted"]:
            count += 1
            if a.get("stage") == stage and a["progress_to"] >= 0.5:
                return count
    raise ValueError(f"missing stage {stage}")


def verify(solver, mesh, ground, folder, out, stages):
    source = folder / "stages.json"
    result = folder / "stage-results.json"
    before = {
        name: sha(path)
        for name, path in zip(
            ("solver", "mesh", "ground", "stages", "result"),
            (solver, mesh, ground, source, result),
            strict=True,
        )
    }
    full = load(result)
    require(
        full["complete"]
        and full["provenance"]["solver_binary_sha256"] == before["solver"],
        "wrong solver or incomplete run",
    )
    selected = load(source)["joint_system"]["contact_quadrature"]
    require(
        selected == full["case"]["joint_system"]["contact_quadrature"],
        "different full case quadrature",
    )
    require(len(set(stages)) == len(stages) and stages, "request distinct stages")
    counts = [location(full, s) for s in stages]
    out.mkdir(parents=True, exist_ok=False)
    reference = canonical(full)
    rests = []
    for s, count in zip(stages, counts, strict=True):
        checkpoint = out / f"checkpoint-{count}.json"
        resumed = out / f"resumed-{count}.json"
        subprocess.run(
            [solver, "checkpoint-stages", mesh, ground, source, str(count), checkpoint],
            check=True,
        )
        saved = load(checkpoint)
        raw = saved["run"]
        success = [a for a in attempts(raw) if a["accepted"]]
        require(
            len(success) == count and success[-1].get("stage") == s,
            "wrong checkpoint location",
        )
        require(
            raw["provenance"] == full["provenance"] == saved["identity"]
            and not raw["complete"],
            "wrong identity",
        )
        require(
            canonical(attempts(raw)) == canonical(attempts(full)[: len(attempts(raw))]),
            "wrong trial history",
        )
        require(
            raw["joint_integration_points"] == full["joint_integration_points"],
            "changed contact layout",
        )
        digest = sha(checkpoint)
        subprocess.run(
            [solver, "resume-stages", mesh, ground, source, checkpoint, resumed],
            check=True,
        )
        require(
            canonical(load(resumed)) == reference,
            "resume differs from uninterrupted solve",
        )
        negatives = []
        for key, val in (
            ("kind", "duffy" if selected["kind"] == "symmetric" else "symmetric"),
            ("order", 4 if selected["order"] != 4 else 5),
        ):
            changed = load(source)
            changed["joint_system"]["contact_quadrature"][key] = val
            candidate = out / f"changed-{count}-{key}.json"
            candidate.write_bytes(json.dumps(changed, allow_nan=False).encode())
            unwanted = out / f"unexpected-{count}-{key}.json"
            negative = subprocess.run(
                [
                    solver,
                    "resume-stages",
                    mesh,
                    ground,
                    candidate,
                    checkpoint,
                    unwanted,
                ],
                capture_output=True,
            )
            require(
                negative.returncode != 0
                and b"checkpoint input/solver hash mismatch" in negative.stderr
                and not unwanted.exists(),
                "different quadrature not rejected before writing",
            )
            negatives.append(key)
        require(sha(checkpoint) == digest, "checkpoint changed")
        rests.append(
            dict(
                stage=s,
                accepted=count,
                progress=success[-1]["progress_to"],
                checkpoint_sha256=digest,
                resumed_sha256=sha(resumed),
                exact_except_elapsed_seconds=True,
                rejected_changes=negatives,
            )
        )
    for name, p in zip(before, (solver, mesh, ground, source, result), strict=True):
        require(before[name] == sha(p), "input changed")
    return dict(
        inputs_sha256=before,
        quadrature=selected,
        points=len(full["joint_integration_points"]),
        frames=len(full["frames"]),
        stable_sha256=hashlib.sha256(reference).hexdigest(),
        restarts=rests,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("solver", "mesh", "ground", "folder", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("stages", nargs="+")
    args = parser.parse_args()
    report = verify(**vars(args))
    with (args.out / "report.json").open("x", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
