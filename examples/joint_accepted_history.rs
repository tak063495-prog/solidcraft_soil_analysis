//! Stream actual accepted displacements and JOINT states, including geostatic steps.
//! The observer supplies no guesses, changes to the load path or stop requests.

use soil_fem_3d::{
    Error, Result,
    ground::Ground,
    mesh::Mesh,
    stage_control::{Observer, Progress},
    stages::{self, Committed, StageCase},
};
use std::{
    cell::RefCell,
    fs::{self, File},
    io::{BufWriter, Write},
    path::PathBuf,
};

type Iterate = (Vec<[f64; 3]>, Vec<usize>);

struct History {
    output: RefCell<BufWriter<File>>,
    latest: RefCell<Option<Iterate>>,
}

impl Observer for History {
    fn on_progress(&self, _: &Progress) -> Result<()> {
        Ok(())
    }

    fn diagnostic_enabled(&self, _: usize, _: f64) -> bool {
        true
    }

    fn on_diagnostic(&self, data: &serde_json::Value) -> Result<()> {
        if data["kind"] == "iterate" {
            let u = serde_json::from_value(data["displacement_m"].clone())?;
            let counts = serde_json::from_value(data["partitions"].clone())?;
            self.latest.replace(Some((u, counts)));
        }
        Ok(())
    }

    fn on_accepted_state(&self, stage: usize, progress: f64, state: &Committed) -> Result<()> {
        let joints = state
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing JOINT history".into()))?;
        // Newton can increase a partition on an intermediate trial. The
        // final jump alone does not determine the accepted partition.
        let (u, counts) = self
            .latest
            .take()
            .ok_or_else(|| Error::Input("missing iterate".into()))?;
        if u != state.displacement_m
            || counts.len() != state.material_states.len() + joints.points.len()
        {
            return Err(Error::Input("inconsistent accepted iterate".into()));
        }
        let mut stream = self.output.borrow_mut();
        serde_json::to_writer(
            &mut *stream,
            &(
                stage,
                progress,
                &state.displacement_m,
                &joints.points,
                &counts[state.material_states.len()..],
            ),
        )?;
        writeln!(stream)?;
        Ok(())
    }
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [mesh, ground, case, folder] = args.as_slice() else {
        return Err(Error::Input(
            "usage: joint_accepted_history MESH GROUND CASE NEW_FOLDER".into(),
        ));
    };
    let mesh: Mesh = serde_json::from_slice(&fs::read(mesh)?)?;
    let ground: Ground = serde_json::from_slice(&fs::read(ground)?)?;
    let case: StageCase = serde_json::from_slice(&fs::read(case)?)?;
    if case.joint_system.is_none() {
        return Err(Error::Input("joint_system required".into()));
    }
    fs::create_dir(folder)?;
    let sink = History {
        latest: RefCell::new(None),
        output: RefCell::new(BufWriter::new(File::create_new(
            folder.join("accepted.jsonl"),
        )?)),
    };
    let run = stages::solve_observed(&mesh, ground, case, &sink)?;
    sink.output.into_inner().flush()?;
    let mut result = BufWriter::new(File::create_new(folder.join("stage-results.json"))?);
    serde_json::to_writer(&mut result, &run)?;
    result.flush()?;
    if !run.complete {
        return Err(Error::Solve(
            run.failure_reason
                .unwrap_or_else(|| "unfinished run".into()),
        ));
    }
    Ok(())
}
