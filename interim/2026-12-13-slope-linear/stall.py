"""Re-evaluate the 4018/4096 failure with a longer basis or a reordered ILU(0)."""

import argparse
import hashlib
import shutil
import subprocess
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, REFERENCE, REVISION, execute

FAILED = "032bd6cd6db5154d0ed9b45c7297b0133eb3ae5716e3e6a740fa394c951ce456"
MODES = ("original", "rcm", "cm", "long")
LAST = "GMRES iteration limit 3000; true residual=9.85542750949053e-10"
STREAM = "3398a218224071ddf134edf02386bfd23a4af4fadd462475f8600e64b359ac5c"


def source(name):
    return subprocess.check_output(
        ["git", "cat-file", "blob", REVISION + ":src/" + name], cwd=ROOT
    )


def linear():
    s = source("linalg.rs").decode().replace("\r\n", "\n")
    changes = (
        (
            "    let ilu = match &options.ilut {",
            """    assert!(options.ilut.is_none());
    let order = stall_order::permutation(&scaled.pattern);
    let ordered = order.as_ref().map(|p| stall_order::permute(&scaled,p));
    let factor_matrix = ordered.as_ref().unwrap_or(&scaled);
    let ilu = match &options.ilut {""",
        ),
        (
            "Ilu0::factor(&scaled, options.pivot_tolerance)?",
            "Ilu0::factor(factor_matrix, options.pivot_tolerance)?",
        ),
        (
            "Preconditioner::Ilu0(_) => matrix.values.len() * size_of::<f64>(),",
            """Preconditioner::Ilu0(_) => matrix.values.len() * size_of::<f64>()
            + ordered.as_ref().map_or(0, |m| m.storage_bytes() + n * size_of::<usize>() + n * size_of::<f64>()),""",
        ),
        (
            "            z.push(ilu.apply(&v[j])?);",
            """            if let Some(p) = order.as_ref() {
                let rhs_ordered: Vec<_> = p.iter().map(|&old| v[j][old]).collect();
                let y = ilu.apply(&rhs_ordered)?;
                let mut x = vec![0.; n];
                for (i, &old) in p.iter().enumerate() { x[old] = y[i]; }
                z.push(x);
            } else {
                z.push(ilu.apply(&v[j])?);
            }""",
        ),
    )
    for a, b in changes:
        require(s.count(a) == 1, "unknown linear solver: " + a)
        s = s.replace(a, b)
    return (s + "\npub mod stall_order;\n").encode()


def check(work):
    files = sources(work)
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == FAILED
        and files["src/stages.rs"]
        == hashlib.sha256(source("stages.rs") + b"\npub mod trial;\n").hexdigest()
        and (work / "src/linalg.rs").read_bytes() == linear()
        and files["src/linalg/stall_order.rs"] == replay.sha(HERE / "stall_order.rs")
        and files["src/stages/trial.rs"] == replay.sha(HERE / "stall_trial.rs"),
        "changed probe",
    )
    return {
        "revision": REVISION,
        "files": files,
        "binary": replay.sha(work / BINARY),
        "input": FAILED,
    }


def validate(job):
    meta = load(job / "job.json")
    status = load(job / "status.json")
    require(
        meta["job_id"] == status["job_id"] == REFERENCE["job_id"]
        and meta["binding"]["identity"] == REFERENCE["identity"]
        and status["state"] == "failed"
        and status["artifact"] == "incomplete.json"
        and status["artifact_sha256"] == FAILED == replay.sha(job / "incomplete.json")
        and status["last_progress"]["reason"] == LAST
        and status["progress_events"] == 4326,
        "wrong stopped job",
    )
    files = {
        "inputs/" + k: REFERENCE["files_sha256"][k]
        for k in ("mesh.json", "ground.json", "case.json")
    }
    files["solver/soil-fem-3d.exe"] = REFERENCE["identity"]["solver_binary_sha256"]
    require(
        meta["binding"]["files_sha256"] == files
        and all(replay.sha(job / name) == digest for name, digest in files.items())
        and replay.sha(job / "progress.jsonl") == STREAM,
        "unexpected job file",
    )


def run(work, job):
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not work.exists()
        and not work.is_relative_to(job),
        "new directory under runs",
    )
    validate(job)
    code = linear()
    frozen(work, REVISION)
    (work / "src/linalg").mkdir(exist_ok=True)
    shutil.copyfile(HERE / "stall_order.rs", work / "src/linalg/stall_order.rs")
    shutil.copyfile(HERE / "stall_trial.rs", work / "src/stages/trial.rs")
    (work / "src/linalg.rs").write_bytes(code)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, MODES)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
