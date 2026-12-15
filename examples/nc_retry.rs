//! Repeat a staged run, retaining the first original-coordinate system rejected
//! by checked polish. Neither the observer nor the file modifies Newton steps.
use nalgebra::{DMatrix, DVector};
use soil_fem_3d::{
    Error, Result,
    stage_control::{Observer, Progress},
    stages,
};
use std::{
    cell::{Cell, RefCell},
    fs,
    path::PathBuf,
};

struct Trace {
    out: PathBuf,
    seen: Cell<usize>,
    event: RefCell<Option<Progress>>,
}
impl Observer for Trace {
    fn on_progress(&self, p: &Progress) -> Result<()> {
        self.event.replace(Some(p.clone()));
        Ok(())
    }
    fn on_dense_retry(
        &self,
        a: &DMatrix<f64>,
        rhs: &DVector<f64>,
        rows: &[Vec<(usize, f64)>],
        reason: &str,
    ) -> Result<()> {
        let count = self.seen.get();
        self.seen.set(count + 1);
        if count == 0 {
            let data = serde_json::json!({"event":self.event.borrow().as_ref(),"reason":reason,
              "matrix_column_major":a.as_slice(),"rhs":rhs.as_slice(),"rows":rows});
            serde_json::to_writer(fs::File::create_new(self.out.join("retry.json"))?, &data)?;
        }
        Ok(())
    }
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [inputs, output] = args.as_slice() else {
        return Err(Error::Input("nc_retry INPUT_DIR NEW_OUTPUT_DIR".into()));
    };
    fs::create_dir(output)?;
    let trace = Trace {
        out: output.clone(),
        seen: Cell::new(0),
        event: RefCell::default(),
    };
    let mesh = serde_json::from_slice(&fs::read(inputs.join("mesh.json"))?)?;
    let ground = serde_json::from_slice(&fs::read(inputs.join("ground.json"))?)?;
    let case = serde_json::from_slice(&fs::read(inputs.join("case.json"))?)?;
    let run = stages::solve_observed(&mesh, ground, case, &trace)?;
    println!(
        "retries={} progress={} complete={}",
        trace.seen.get(),
        run.last_committed.stage_progress,
        run.complete
    );
    serde_json::to_writer(fs::File::create_new(output.join("observed.json"))?, &run)?;
    Ok(())
}
