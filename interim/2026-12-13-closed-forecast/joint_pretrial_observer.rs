//! Prospective check on a fresh two-stage displacement-controlled trajectory.
//! Committed states are copied only after acceptance. Every prediction is written
//! before the corresponding coarse equilibrium is attempted.
use nalgebra::{DMatrix, DVector};
use serde::Deserialize;
use soil_fem_3d::{
    Error, Result,
    ground::Ground,
    joint_law::PointState,
    joints::{ClosedForecaster, Model},
    mesh::Mesh,
    stage_control::{Kind, Observer, Progress},
    stages::{self, Committed, StageCase},
};
use std::{
    cell::RefCell,
    fs::{self, File},
    io::{BufWriter, Write},
    path::PathBuf,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Operators {
    stiffness: Vec<Vec<f64>>,
    free_rows: Vec<Vec<f64>>,
    lift: Vec<f64>,
    base: f64,
}

struct Parent {
    stage: usize,
    progress: f64,
    points: Vec<PointState>,
}

struct Prospective<'a> {
    model: ClosedForecaster<'a>,
    parent: RefCell<Option<Parent>>,
    base: f64,
    minimum: f64,
    stream: RefCell<BufWriter<File>>,
}

impl Observer for Prospective<'_> {
    fn on_accepted_state(&self, stage: usize, progress: f64, state: &Committed) -> Result<()> {
        let joints = state
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing joint state".into()))?;
        self.parent.replace(Some(Parent {
            stage,
            progress,
            points: joints.points.clone(),
        }));
        Ok(())
    }

    fn on_progress(&self, p: &Progress) -> Result<()> {
        if p.stage_index != 2 || p.kind != Kind::AttemptStarted {
            return Ok(());
        }
        let state = self.parent.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| Error::Input("missing parent".into()))?;
        let start = match state.stage {
            1 if state.progress == 1. => 0.,
            2 => state.progress,
            _ => return Err(Error::Input("unexpected stage".into())),
        };
        let h = p.progress - start;
        let (forecast, reason) = match self
            .model
            .predict(&state.points, h, self.base, self.minimum)
        {
            Ok(f) => (Some(f), None),
            Err(e) => (None, Some(e.to_string())),
        };
        let mut stream = self.stream.borrow_mut();
        serde_json::to_writer(
            &mut *stream,
            &serde_json::json!({
                "from":start,"to":p.progress,
                "parent_sha256":soil_fem_3d::checkpoint::hash_json(&state.points)?,
                "forecast":forecast,"unavailable":reason,
            }),
        )?;
        writeln!(stream)?;
        stream.flush()?;
        Ok(())
    }
}

fn main() -> Result<()> {
    let paths: Vec<_> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [mesh, ground, case, ops, out] = paths.as_slice() else {
        return Err(Error::Input(
            "expected MESH GROUND CASE OPERATORS NEW_FOLDER".into(),
        ));
    };
    let mesh: Mesh = serde_json::from_slice(&fs::read(mesh)?)?;
    let ground: Ground = serde_json::from_slice(&fs::read(ground)?)?;
    let data = fs::read(case)?;
    let raw: serde_json::Value = serde_json::from_slice(&data)?;
    let case: StageCase = serde_json::from_slice(&data)?;
    let ops: Operators = serde_json::from_slice(&fs::read(ops)?)?;
    if case.stages.len() != 2
        || raw["stages"][1]["name"] != "probe"
        || raw["stages"][1]["initial_increment"].as_f64() != Some(ops.base)
    {
        return Err(Error::Input("wrong diagnostic path".into()));
    }
    let cfg = case
        .joint_system
        .clone()
        .ok_or_else(|| Error::Input("missing contact".into()))?;
    let model = Model::new(&mesh, cfg)?;
    let n = ops.lift.len();
    let matrix = |rows: Vec<Vec<f64>>| -> Result<DMatrix<f64>> {
        if rows.iter().any(|row| row.len() != n) {
            return Err(Error::Input("wrong operator size".into()));
        }
        Ok(DMatrix::from_fn(rows.len(), n, |i, j| rows[i][j]))
    };
    let forecast = model.closed_forecaster(
        &matrix(ops.stiffness)?,
        &matrix(ops.free_rows)?,
        &DVector::from(ops.lift),
    )?;
    fs::create_dir(out)?;
    let observer = Prospective {
        model: forecast,
        base: ops.base,
        minimum: case.settings.minimum_increment,
        parent: RefCell::new(None),
        stream: RefCell::new(BufWriter::new(File::create_new(
            out.join("forecast.jsonl"),
        )?)),
    };
    let run = stages::solve_observed(&mesh, ground, case, &observer)?;
    observer.stream.into_inner().flush()?;
    let mut file = BufWriter::new(File::create_new(out.join("stage-results.json"))?);
    serde_json::to_writer(&mut file, &run)?;
    file.flush()?;
    println!(
        "{} frames, {} construction attempts",
        run.frames.len(),
        run.attempts.len()
    );
    if !run.complete {
        return Err(Error::Solve(run.failure_reason.unwrap_or_default()));
    }
    Ok(())
}
