//! Replay NC-01 from the input deck. Only supply a displacement at the
//! previously rejected target, after reproducing the accepted origin exactly.
//! Never import constitutive history or alter a staged job / checkpoint.
use serde::Deserialize;
use soil_fem_3d::{
    Error, Result,
    checkpoint::{hash_file, hash_json},
    stage_control::{Observer, Progress},
    stages::{self, Committed, Run},
};
use std::{cell::Cell, fs, path::PathBuf};

#[derive(Deserialize)]
struct Probe {
    source: String,
    snapshot: String,
    origin: f64,
    target: f64,
}
#[derive(Deserialize)]
struct Guess {
    progress: f64,
    displacement_m: Vec<[f64; 3]>,
}
struct Replay {
    probe: Probe,
    guess: Guess,
    expected: String,
    at_origin: Cell<bool>,
    used: Cell<bool>,
    events: Cell<usize>,
}
impl Observer for Replay {
    fn on_progress(&self, p: &Progress) -> Result<()> {
        let n = self.events.get() + 1;
        self.events.set(n);
        if n.is_multiple_of(200) || self.used.get() {
            println!(
                "{} {} {} {:?} {:?}",
                n, p.stage, p.progress, p.kind, p.relative_force_residual
            );
        }
        Ok(())
    }
    fn on_accepted_state(&self, stage: usize, x: f64, state: &Committed) -> Result<()> {
        let at = stage == 3 && x == self.probe.origin;
        if at && hash_json(state)? != self.expected {
            return Err(Error::Control(
                "accepted origin differs from reference".into(),
            ));
        }
        self.at_origin.set(at);
        Ok(())
    }
    fn c01_initial_displacement(&self, stage: usize, x: f64) -> Result<Option<Vec<[f64; 3]>>> {
        if self.at_origin.get() && stage == 3 && x == self.probe.target && !self.used.replace(true)
        {
            println!("predictor {} -> {}", self.probe.origin, x);
            return Ok(Some(self.guess.displacement_m.clone()));
        }
        Ok(None)
    }
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [job, folder, out] = args.as_slice() else {
        return Err(Error::Input("nc_predictor JOB PROBE_DIR NEW_JSON".into()));
    };
    let probe: Probe = serde_json::from_slice(&fs::read(folder.join("report.json"))?)?;
    let trial = folder.join("fixed.json");
    let source = job.join("incomplete.json");
    let guess: Guess = serde_json::from_slice(&fs::read(&trial)?)?;
    let reference: Run = serde_json::from_slice(&fs::read(&source)?)?;
    let inputs = job.join("inputs");
    let mesh = serde_json::from_slice(&fs::read(inputs.join("mesh.json"))?)?;
    let case: stages::StageCase = serde_json::from_slice(&fs::read(inputs.join("case.json"))?)?;
    let ground = serde_json::from_slice(&fs::read(inputs.join("ground.json"))?)?;
    let last = reference
        .attempts
        .last()
        .ok_or_else(|| Error::Input("missing attempts".into()))?;
    if out.exists()
        || probe.source != hash_file(&source)?
        || probe.snapshot != hash_file(&trial)?
        || guess.progress != probe.target
        || reference.complete
        || last.accepted
        || last.progress_from != probe.origin
        || last.progress_to != probe.target
        || reference.last_committed.stage_index != 3
        || reference.last_committed.stage_progress != probe.origin
        || !case.settings.mcc_midpoint_refinement
        || !case.settings.mcc_recheck_step
        || reference.provenance.mesh_sha256 != hash_json(&mesh)?
        || reference.provenance.case_sha256 != hash_json(&case)?
        || reference.provenance.ground_sha256 != hash_json(&ground)?
    {
        return Err(Error::Input(
            "inconsistent prediction or existing output".into(),
        ));
    }
    let replay = Replay {
        probe,
        guess,
        expected: hash_json(&reference.last_committed)?,
        at_origin: Cell::new(false),
        used: Cell::new(false),
        events: Cell::new(0),
    };
    let run = stages::solve_observed(&mesh, ground, case, &replay)?;
    if !replay.used.get() {
        return Err(Error::Control(
            "replay did not reach the same attempted step".into(),
        ));
    }
    println!(
        "complete={} last={}",
        run.complete, run.last_committed.stage_progress
    );
    serde_json::to_writer(fs::File::create_new(out)?, &run)?;
    Ok(())
}
