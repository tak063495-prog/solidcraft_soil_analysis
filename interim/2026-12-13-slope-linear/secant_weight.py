"""Compare a full secant predictor with its interpolants at the frozen gravity target."""

import argparse
from pathlib import Path

import partition_limit
import partition_search
from column_probe import inject

MODE = "secant_weight"

SCREEN = """
        assert!(secant_seed && stage == 0);
        assert_eq!(progress, 4069. / 4096.);
        assert!(constrained_start.iter().flatten().zip(old.displacement_m.iter().flatten())
            .all(|(x,y)| (x-y).abs()<=1e-14));
        let mut lowest = f64::INFINITY;
        let mut selected = None;
        let mut winner = 8;
        let mut samples = Vec::new();
        for k in (0..=8).rev() {
            if std::path::Path::new("stop").exists() {
                return Err(Error::Control("probe stop".to_owned()));
            }
            let mut guess = u.clone();
            if k != 8 {
                for (node, start) in guess.iter_mut().zip(&constrained_start) {
                    for j in 0..3 {
                        node[j] = start[j] + (node[j]-start[j])*(k as f64 / 8.);
                    }
                }
            }
            if let Some(t) = &dofs.transform {
                let flat: Vec<_> = guess.iter().flatten().copied().collect();
                let projected = t.expand(&t.reduce(&flat));
                for (g, value) in projected.into_iter().enumerate() {
                    if dofs.active_nodes[g / 3] {
                        assert!((flat[g] - (t.offset[g] + value)).abs() <= 1e-14);
                    }
                }
            }
            let required = self.predictor_partitions(old, &guess, &active, settings)?;
            assert!(required.iter().zip(&partitions).all(|(n,m)| n<=m));
            let trial = self.evaluate(old,&guess,&active,&dofs,settings, EvaluationMode {
                structures:true,anchor_control:anchor_control.as_ref(),tangent:false,
                partitions:Some(&partitions),factor:Some(boundary_factor),
            })?;
            let residual: Vec<_> = target.iter().zip(&trial.internal).map(|(a,b)|a-b).collect();
            let reduced = self.reduce(&residual,&dofs);
            let value = reduced.norm()/scale;
            assert!(value.is_finite() && reduced.len()==19320);
            let delta = guess.iter().flatten().zip(constrained_start.iter().flatten())
                .map(|(a,b)|(a-b)*(a-b)).sum::<f64>().sqrt();
            samples.push(serde_json::json!({"eighths":k,"force":value,
                "norm_m":delta,"maximum":required.iter().max(),
                "allocated":partitions.iter().max(),"sum":required.iter().sum::<usize>(),
                "allocated_sum":partitions.iter().sum::<usize>()}));
            if value < lowest {
                lowest = value;
                winner = k;
                selected = Some(guess);
            }
        }
        let output = std::fs::File::create_new("seeds.json").unwrap();
        serde_json::to_writer(output,&serde_json::json!({
            "samples":samples,"winner":winner,"minimum":lowest
        })).unwrap();
        if winner == 8 {
            return Err(Error::Solve("unchanged initial predictor; no repeated solve".to_owned()));
        }
        u=selected.unwrap();
"""


def code():
    files = partition_search.code()
    name = "src/stages/trial.rs"
    files[name] = inject(files[name].decode(), partition_search.MODE, MODE).encode()
    name = "src/stages.rs"
    site = "        let mut linear_solves = Vec::new();"
    files[name] = inject(files[name].decode(), site, SCREEN + site).encode()
    return files


def check(folder):
    return partition_limit.check(folder, code)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    partition_limit.run(args.work.resolve(), args.job.resolve(), mode=MODE, build=code)
