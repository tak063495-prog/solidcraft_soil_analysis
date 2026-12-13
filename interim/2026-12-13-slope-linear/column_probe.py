"""Test a strictly guarded four-sweep correction before evaluating the first compensated candidate."""

import argparse
import shutil
import subprocess
from pathlib import Path

import late_switch
import wider
from compare import require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, execute

MODE = "coordinates"


def inject(text, old, new):
    require(text.count(old) == 1, "unexpected site " + old)
    return text.replace(old, new)


def code():
    driver = wider.driver().decode()
    driver = inject(driver, '"wider"', '"coordinates"')
    driver = inject(driver, "100..=101", "100..=102")
    driver = inject(driver, "[4072.,4070.]", "[4072.,4070.,4069.]")
    stages = inject(
        wider.solver().decode(),
        "report.attempts.len() == 101",
        "report.attempts.len() == 102",
    )
    raw = subprocess.check_output(
        ["git", "cat-file", "blob", wider.VERSION + ":src/linalg.rs"], cwd=ROOT
    ).decode()
    first = "    gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || false)"
    raw = inject(
        raw,
        first,
        '    gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || std::path::Path::new("stop").exists())',
    )
    start = "    let started = Instant::now();"
    raw = inject(
        raw,
        start,
        start
        + """
    use std::sync::atomic::{AtomicUsize,Ordering};
    static ID:AtomicUsize=AtomicUsize::new(0);
    let probe_id=ID.fetch_add(1,Ordering::Relaxed)+1;""",
    )
    candidate = "                let true_residual = matrix.true_residual(&next, rhs)?;"
    raw = inject(
        raw,
        candidate,
        """                let next = if compensate && iterations == 1501
                    && matrix.true_residual(&next, rhs)? > tolerance {
                    examine(probe_id, matrix, rhs, next, tolerance)?
                } else { next };
"""
        + candidate,
    )
    src = (HERE / "column_relax.rs").read_text(encoding="utf8")
    system = src[src.index("struct System") : src.index("    fn load(")]
    system += src[src.index("    fn standard(") : src.index("    fn report(")] + "}\n"
    system = inject(
        system,
        'assert!(!Path::new("stop").exists(), "stop requested");',
        'if std::path::Path::new("stop").exists() { return changed; }',
    )
    src = (
        raw + "\n" + system + (HERE / "column_probe.rs.inc").read_text(encoding="utf8")
    )
    return {
        "src/stages.rs": stages.encode(),
        "src/stages/trial.rs": driver.encode(),
        "src/linalg.rs": src.encode(),
    }


def check(work):
    require(
        all((work / path).read_bytes() == raw for path, raw in code().items())
        and replay.sha(work / "mesh.json")
        == late_switch.REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == late_switch.FAILED,
        "changed source or system",
    )
    return {
        "revision": wider.VERSION,
        "binary": replay.sha(work / BINARY),
        "files": sources(work),
        "input": late_switch.FAILED,
    }


def run(work, job):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "fresh folder outside stopped job",
    )
    late_switch.validate(job)
    files = code()
    frozen(work, wider.VERSION)
    for name, raw in files.items():
        (work / name).write_bytes(raw)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, (MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
