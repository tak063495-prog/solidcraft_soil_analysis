//! Read one midpoint point request per line. No parent is ever committed.
use serde::Deserialize;
use serde_json::{Value, json};
use soil_fem_3d::{
    Error, Result,
    mcc::{Integration, Parameters, State},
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

fn evaluate(r: &Request, retry: bool) -> Result<Value> {
    if r.law.integration != Integration::Midpoint || r.id.is_empty() {
        return Err(Error::Input("expected named midpoint request".into()));
    }
    let mut attempts = Vec::new();
    let mut count = r.count;
    loop {
        // This path never evaluates derivatives, including for both FD endpoints.
        let direct = r.law.integrate_partition(&r.state, r.strain, count);
        if !retry {
            return Ok(match direct {
                Ok(u) => json!({"update":u,"error":null}),
                Err(e) => json!({"error":e.to_string()}),
            });
        }
        let analytic = r
            .law
            .implicit_stress_tangent_partition(&r.state, r.strain, count);
        match (direct, analytic) {
            (Ok(u), Ok((v, d))) => {
                if serde_json::to_vec(&u)? != serde_json::to_vec(&v)?
                    || !d.iter().all(|x| x.is_finite())
                {
                    return Err(Error::Material("inconsistent midpoint tangent".into()));
                }
                attempts.push(json!({"count":count,"error":null}));
                return Ok(json!({"attempts":attempts,"update":u,
                    "tangent_column_major":d.as_slice(),"error":null}));
            }
            (Err(a), Err(b)) if a.to_string() == b.to_string() => {
                attempts.push(json!({"count":count,"error":a.to_string()}));
                if attempts.len() == 1
                    && (1..=50_000).contains(&count)
                    && matches!(&a, Error::Material(msg) if msg=="midpoint local line search failed")
                {
                    count *= 2;
                } else {
                    return Ok(json!({"attempts":attempts,"error":a.to_string()}));
                }
            }
            _ => return Err(Error::Material("primal and tangent outcomes differ".into())),
        }
    }
}

fn main() -> Result<()> {
    let retry = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [arg] if arg == "--primal" => false,
        [arg] if arg == "--retry-once" => true,
        _ => return Err(Error::Input("choose --primal or --retry-once".into())),
    };
    let mut out = io::BufWriter::new(io::stdout().lock());
    let mut any = false;
    for (index, line) in io::stdin().lock().lines().enumerate() {
        let r: Request = serde_json::from_str(&line?)?;
        let mut row = evaluate(&r, retry)?;
        row["index"] = json!(index);
        row["event"] = json!("end");
        row["id"] = json!(r.id);
        row["point"] = json!(r.point);
        writeln!(out, "{row}")?;
        any = true;
    }
    if !any {
        return Err(Error::Input("empty requests".into()));
    }
    out.flush()?;
    Ok(())
}
