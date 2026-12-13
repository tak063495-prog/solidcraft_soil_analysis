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
    let mut out = io::BufWriter::new(io::stdout().lock());
    for (index, line) in io::stdin().lock().lines().enumerate() {
        let r: Request = serde_json::from_str(&line?)?;
        if r.id.is_empty() {
            return Err(Error::Input("expected a request id".into()));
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
