"""Isolate the minimum increment and bound growth before material repartition."""

import argparse
import shutil
from pathlib import Path

import column_probe
import late_switch
import wider
from column_probe import inject
from compare import require
from experiment import ROOT, frozen, replay, sources
from retain import BINARY, execute

MODE = "partition_limit"


def trial_code():
    code = late_switch.driver().decode()
    code = inject(code, late_switch.MODE, MODE)
    code = inject(code, "drop_tolerance: 0.001,", "drop_tolerance: 0.0001,")
    code = inject(code, "fill_limit: 200,", "fill_limit: 400,")
    line = "options.ilut_after_restarts = Some(3);"
    return inject(
        code,
        line,
        line
        + """
    assert!(options.compensate_after_restarts.is_none());
    options.compensate_after_restarts = Some(3);""",
    )


def instrument(code):
    start = "            let current_required = if contact_trust {"
    code = inject(
        code,
        start,
        """
            assert!(stage == 0 && !contact_trust && self.joints.is_none());
            assert_eq!(progress, 4069. / 4096.);
            assert_eq!(correction.len(), 19320);
            assert_eq!(partitions.len(), 129600);
            let contact_trust = true;
            let record = |row: serde_json::Value| {
                use std::io::Write;
                let mut out = std::fs::OpenOptions::new()
                    .append(true).create(true).open("search.jsonl").unwrap();
                writeln!(out, "{}", row).unwrap();
            };
"""
        + start,
    )
    marker = "            let candidate_at = |weight: f64| {"
    code = inject(
        code,
        marker,
        """
            record(serde_json::json!({"event":"direction","iteration":iteration,
                "norm":correction.norm(), "max_abs":correction.amax(),
                "current_max":current_required.iter().max(),
                "allocated_max":partitions.iter().max(),
                "current_sum":current_required.iter().sum::<usize>(),
                "allocated_sum":partitions.iter().sum::<usize>(),
                "before":relative}));
"""
        + marker,
    )
    marker = "                    // Backtrack a wild Newton trial"
    code = inject(
        code,
        marker,
        """
                    let mut limited = 0;
                    let mut changed = 0;
                    let mut peak = 0;
                    for (q, &n) in required.iter().enumerate() {
                        if n > (current_required[q] * 2).max(4) { limited += 1; }
                        if n > partitions[q] { changed += 1; }
                        if n > required[peak] { peak = q; }
                    }
                    record(serde_json::json!({"event":"proposal","iteration":iteration,
                        "alpha":alpha,"maximum":required[peak],"peak":peak,
                        "current_at_peak":current_required[peak],"limited":limited,
                        "changed":changed,"needed_sum":required.iter().sum::<usize>()}));
"""
        + marker,
    )
    marker = "                            if take {"
    code = inject(
        code,
        marker,
        """
                            record(serde_json::json!({"event":"restart","iteration":iteration,
                                "alpha":alpha, "refreshed":refreshed / scale,
                                "trial":trial.map(|v|v / scale), "take":take,
                                "new_max":partitions.iter().max(),
                                "new_sum":partitions.iter().sum::<usize>()}));
"""
        + marker,
    )
    marker = "                    best_candidate_relative ="
    code = inject(
        code,
        marker,
        """
                    record(serde_json::json!({"event":"search","iteration":iteration,
                        "alpha":alpha, "trial":self.reduce(&r, &dofs).norm() / scale,
                        "take":self.reduce(&r, &dofs).norm() < reduced.norm() * (1. - 1e-4 * alpha)}));
"""
        + marker,
    )
    return code


def code():
    files = column_probe.code()
    files["src/stages/trial.rs"] = trial_code().encode()
    files["src/stages.rs"] = instrument(files["src/stages.rs"].decode()).encode()
    return files


def check(folder, build=code):
    require(
        all((folder / name).read_bytes() == raw for name, raw in build().items())
        and replay.sha(folder / "mesh.json")
        == late_switch.REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(folder / "incomplete.json") == late_switch.FAILED,
        "different probe inputs",
    )
    return {
        "revision": wider.VERSION,
        "binary": replay.sha(folder / BINARY),
        "files": sources(folder),
        "input": late_switch.FAILED,
    }


def run(work, job, *, mode=MODE, build=code):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "fresh folder outside parent job",
    )
    late_switch.validate(job)
    files = build()
    frozen(work, wider.VERSION)
    for path, raw in files.items():
        (work / path).write_bytes(raw)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    execute(work, lambda folder: check(folder, build), (mode,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
