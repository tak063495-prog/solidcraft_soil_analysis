"""Backtrack a rejected repartition correction before paying for another linear solve."""

import argparse
from pathlib import Path

import partition_limit as limited
from column_probe import inject

MODE = "partition_search"

SEARCH = """
                            if !take {
                                let mut weight = alpha * 0.5;
                                let mut picked = None;
                                while weight >= 1. / 32768. {
                                    if std::path::Path::new("stop").exists() {
                                        return Err(Error::Control("probe stop".to_owned()));
                                    }
                                    let shorter = candidate_at(weight);
                                    let proposed = self.predictor_partitions(
                                        old, &shorter, &active, settings)?;
                                    let covered = proposed.iter().zip(&partitions)
                                        .all(|(need, have)| need <= have);
                                    let result = if covered {
                                        match norm_at(&shorter) {
                                            Ok(value) if value.is_finite() => Some(value),
                                            Ok(_) | Err(Error::Material(_) | Error::Solve(_)) => None,
                                            Err(error) => return Err(error),
                                        }
                                    } else { None };
                                    let use_point = result.is_some_and(|v|
                                        v < refreshed.min(reduced.norm()) * (1. - 1e-4 * weight));
                                    record(serde_json::json!({"event":"shorter","iteration":iteration,
                                        "alpha":weight,"covered":covered,"take":use_point,
                                        "trial":result.map(|v|v / scale),
                                        "maximum":proposed.iter().max(),
                                        "needed_sum":proposed.iter().sum::<usize>()}));
                                    if use_point {
                                        picked = Some(shorter);
                                        break;
                                    }
                                    weight *= 0.5;
                                }
                                if let Some(shorter) = picked {
                                    u = shorter;
                                    partition_restart = Some("material_repartition_step");
                                    break;
                                }
                            }
"""


def code():
    files = limited.code()
    files["src/stages/trial.rs"] = inject(
        limited.trial_code(), limited.MODE, MODE
    ).encode()
    site = "                            if take {"
    files["src/stages.rs"] = inject(
        files["src/stages.rs"].decode(), site, SEARCH + site
    ).encode()
    return files


def check(folder):
    return limited.check(folder, code)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    limited.run(args.work.resolve(), args.job.resolve(), mode=MODE, build=code)
