//! Diagnostic only. Read an archived state and never write a resumable checkpoint.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::path::Path;

struct Trace<'a>(&'a Path);

impl Observer for Trace<'_> {
    fn on_progress(&self, event: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(event)?);
        Ok(())
    }
    fn stop_requested(&self) -> Result<bool> {
        Ok(self.0.exists())
    }
}

pub fn probe(directory: &Path, mode: &str) -> Result<()> {
    assert_eq!(mode, "retain");
    let checkpoint = directory.join("origin.json");
    let digest = hash_file(&checkpoint)?;
    assert_eq!(
        digest,
        "265e761cff405a5836f1f37d3418ac5c2adcd70364149562fff5687ceb893a3b"
    );
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(checkpoint)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.identity, saved.run.provenance);
    assert_eq!(saved.run_sha256, hash_json(&saved.run)?);
    assert_eq!(
        saved.run_sha256,
        "1bde2f7dec17f2257161e976e8fbd056b315210638dad84d73814cf86968d79f"
    );
    let run = saved.run;
    assert_eq!(run.failure_reason.as_deref(), Some("checkpoint_requested"));
    assert!(!run.complete && run.frames.is_empty());
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    mesh.validate()?;
    run.ground.validate()?;
    run.case.validate()?;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&run.case)?, run.provenance.case_sha256);
    let settings = &run.case.settings;
    assert!(!settings.geostatic_aitken && settings.geostatic_secant);
    assert_eq!(settings.tangent_perturbation, 1e-9);
    assert_eq!(settings.minimum_increment, 1. / 4096.);
    assert_eq!(settings.maximum_newton_iterations, 35);
    assert_eq!(settings.relative_force_tolerance, 1e-8);
    assert_eq!(settings.relative_linear_tolerance, 1e-10);
    let old = run.geostatic.unwrap();
    let parent = hash_json(&old.last_committed)?;
    assert_eq!(hash_json(&run.last_committed)?, parent);
    let count = old.attempts.len();
    assert_eq!(count, 156);
    assert_eq!(old.attempts.iter().filter(|a| !a.accepted).count(), 4);
    assert!(old.secant_previous.is_some() && !old.complete);
    assert_eq!(old.progress, 0.947265625);
    assert_eq!(old.next_increment, 1. / 512.);
    let stop = directory.join("stop");
    let trace = Trace(&stop);
    let mut model = Model::new(&mesh, &run.ground, &run.case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"source","result":digest,"parent":parent,
        "binary":hash_file(&std::env::current_exe()?)?,"settings":settings})
    );
    let (report, n) = equilibrate(&model, old.seed.clone(), Some(old), Some(8))?;
    let attempts = &report.attempts[count..];
    assert_eq!(n, attempts.iter().filter(|a| a.accepted).count());
    assert!(
        attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    let mut file = std::io::BufWriter::new(std::fs::File::create_new(
        directory.join("candidate-fields.json"),
    )?);
    serde_json::to_writer(&mut file, &report.last_committed)?;
    std::io::Write::flush(&mut file)?;
    println!(
        "{}",
        json!({"kind":"outcome","accepted":n,
        "attempts":attempts.len(),"state":hash_json(&report.last_committed)?,
        "progress":report.progress,"reason":report.failure_reason})
    );
    Ok(())
}
