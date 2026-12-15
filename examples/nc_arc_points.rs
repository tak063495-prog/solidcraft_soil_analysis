//! Stateless with respect to rejected trials. The diagnostic driver explicitly
//! commits only a converged equilibrium along the excavation continuation.
use serde::Deserialize;
use soil_fem_3d::mcc::{Integration, Parameters, State};
use std::io::{BufRead, Write};

#[derive(Deserialize)]
struct Input {
    law: Parameters,
    states: Vec<State>,
    maximum_substep: f64,
    strain_limit: f64,
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut lines = std::io::stdin().lock().lines();
    let mut input: Input = serde_json::from_str(&lines.next().ok_or("input missing")??)?;
    let n = input.states.len();
    if input.law.integration != Integration::Midpoint
        || n == 0
        || !(input.maximum_substep > 0. && input.strain_limit > 0.)
    {
        return Err("expected midpoint with positive strain controls".into());
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let mut sub = vec![1; n];
    let mut trial = None;
    for line in lines {
        let line = line?;
        match line.as_str() {
            "commit" => {
                input.states = trial.take().ok_or("missing trial")?;
                sub.fill(1);
                continue;
            }
            "reset" => {
                trial = None;
                sub.fill(1);
                continue;
            }
            "states" => {
                serde_json::to_writer(&mut out, &input.states)?;
                writeln!(out)?;
                out.flush()?;
                continue;
            }
            _ => (),
        }
        let strains: Vec<[f64; 6]> = serde_json::from_str(&line)?;
        if strains.len() != n {
            return Err("strain count".into());
        }
        trial = None;
        let mut results = Vec::with_capacity(n);
        let mut next = Vec::with_capacity(n);
        for ((de, old), k) in strains.into_iter().zip(&input.states).zip(&mut sub) {
            let size = de.iter().map(|x| x.abs()).sum::<f64>();
            if size > input.strain_limit {
                break;
            }
            let minimum = (size / input.maximum_substep).ceil().max(1.) as usize;
            let count = match input.law.refined_midpoint_substeps(old, de, minimum, *k) {
                Ok(value) => value,
                Err(soil_fem_3d::Error::Material(_)) => break,
                Err(e) => return Err(e.into()),
            };
            *k = (*k).max(count);
            let (update, m) = input.law.implicit_stress_tangent_partition(old, de, *k)?;
            let mut values = [0.; 42];
            values[..6].copy_from_slice(&update.state.effective_stress_compression_positive_kpa);
            values[6..].copy_from_slice(m.as_slice());
            results.push(values);
            next.push(update.state);
        }
        if next.len() != n {
            writeln!(out, "retry")?;
        } else {
            trial = Some(next);
            writeln!(out, "{}", sub.iter().max().unwrap())?;
            for row in results {
                for x in row {
                    out.write_all(&x.to_le_bytes())?;
                }
            }
        }
        out.flush()?;
    }
    Ok(())
}
