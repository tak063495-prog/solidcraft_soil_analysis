//! Screen normalized or physical MCC point requests, one JSON object per line.
use serde::Deserialize;
use serde_json::json;
use soil_fem_3d::{
    Error, Result,
    mcc::{Parameters, State},
};
use std::io::{self, BufRead, Write};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    id: String,
    point: usize,
    law: Parameters,
    state: State,
    strain: [f64; 6],
    count: usize,
}

fn main() -> Result<()> {
    let refined = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [mode] if mode == "--refined" => true,
        _ => return Err(Error::Input("expected --refined or no arguments".into())),
    };
    let mut out = io::BufWriter::new(io::stdout().lock());
    for (index, line) in io::stdin().lock().lines().enumerate() {
        let r: Request = serde_json::from_str(&line?)?;
        if r.id.is_empty() {
            return Err(Error::Input("expected a request id".into()));
        }
        if refined {
            let n = r
                .law
                .refined_midpoint_substeps(&r.state, r.strain, r.count, r.count)?;
            let frozen = r
                .law
                .refined_midpoint_substeps(&r.state, r.strain, r.count, n)?;
            let (update, tangent) = r
                .law
                .implicit_stress_tangent_partition(&r.state, r.strain, n)?;
            let primal = r.law.integrate_partition(&r.state, r.strain, n)?;
            if n != frozen || serde_json::to_vec(&primal)? != serde_json::to_vec(&update)? {
                return Err(Error::Material(format!(
                    "inconsistent midpoint response at {}",
                    r.id
                )));
            }
            let result = json!({"index":index,"id":r.id,"point":r.point,
                "update": update, "tangent_column_major": tangent.as_slice()});
            writeln!(out, "{result}")?;
            continue;
        }
        let study = r
            .law
            .midpoint_partition_study(&r.state, r.strain, r.count, 64, 1e-3)?;
        let selected = study.selected.map(|(update, tangent)| {
            json!({
                "update": update, "tangent_column_major": tangent.as_slice()
            })
        });
        let result = json!({"index":index,"id":r.id,"point":r.point,
            "attempts":study.attempts, "selected":selected});
        writeln!(out, "{result}")?;
    }
    out.flush()?;
    Ok(())
}
