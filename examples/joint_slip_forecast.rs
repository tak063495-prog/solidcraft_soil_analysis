//! Offline observer. Usage: joint_slip_forecast system.json parents.jsonl output.jsonl
use nalgebra::{DMatrix, DVector};
use serde::Deserialize;
use soil_fem_3d::{
    joint_law::PointState,
    joints::{Configuration, Model},
    mesh::Mesh,
};
use std::{
    env,
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct System {
    mesh: Mesh,
    configuration: Configuration,
    stiffness: Vec<Vec<f64>>,
    free_rows: Vec<Vec<f64>>,
    lift: Vec<f64>,
    base: f64,
    minimum: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Parent {
    attempt: usize,
    h: f64,
    points: Vec<PointState>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let [system, history, out] = args.as_slice() else {
        return Err("expected system.json parents.jsonl output.jsonl".into());
    };
    let s: System = serde_json::from_reader(BufReader::new(File::open(system)?))?;
    let n = s.lift.len();
    let matrix = |rows: Vec<Vec<f64>>| -> Result<DMatrix<f64>, &'static str> {
        if rows.iter().any(|row| row.len() != n) {
            return Err("invalid matrix width");
        }
        Ok(DMatrix::from_fn(rows.len(), n, |i, j| rows[i][j]))
    };
    let model = Model::new(&s.mesh, s.configuration)?;
    let observer = model.closed_forecaster(
        &matrix(s.stiffness)?,
        &matrix(s.free_rows)?,
        &DVector::from(s.lift),
    )?;
    let file = BufReader::new(File::open(history)?);
    let mut writer = BufWriter::new(File::create_new(out)?);
    let mut count = 0;
    for line in file.lines() {
        let row: Parent = serde_json::from_str(&line?)?;
        let forecast = observer
            .predict(&row.points, row.h, s.base, s.minimum)
            .map_err(|e| format!("attempt {}: {e}", row.attempt))?;
        serde_json::to_writer(&mut writer, &(row.attempt, forecast))?;
        writeln!(writer)?;
        count += 1;
    }
    writer.flush()?;
    if count == 0 {
        return Err("empty history".into());
    }
    println!("{count} forecasts");
    Ok(())
}
