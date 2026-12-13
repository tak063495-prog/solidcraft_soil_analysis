//! Replay only the exhausted 1/4096 trial in memory. Never produce a checkpoint.
use super::*;
use crate::checkpoint::{hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::path::Path;

struct Trace<'a>(&'a Path);
impl Observer for Trace<'_> {
    fn stop_requested(&self) -> Result<bool> {
        Ok(self.0.exists())
    }
    fn on_progress(&self, event: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(event)?);
        Ok(())
    }
}

pub fn probe(directory: &Path, mode: &str) -> Result<()> {
    assert_eq!(mode, "n60");
    let trace = Trace(&directory.join("stop"));
    assert!(!trace.stop_requested()?);
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let input = directory.join("incomplete.json");
    let digest = hash_file(&input)?;
    assert_eq!(
        digest,
        "bc6523f9d97d9f8ae590bd957be3a6f10c447849379479e52091ea93ac799bcc"
    );
    let run: Run = serde_json::from_slice(&std::fs::read(&input)?)?;
    assert_eq!(run.schema, "soil-fem-stage-result/4");
    assert_eq!(
        run.provenance.solver_binary_sha256,
        "f9a1501170f9a0ff1e0b9c8771a73c33fa9507da6125ee687d639fa7f471cc42"
    );
    let mut case = run.case;
    mesh.validate()?;
    run.ground.validate()?;
    case.validate()?;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&case)?, run.provenance.case_sha256);
    let mut saved = run.geostatic.expect("missing initial equilibrium");
    assert!(!run.complete && !saved.complete && run.frames.is_empty());
    assert_eq!(saved.progress, 2984. / 4096.);
    assert_eq!(saved.next_increment, 1. / 8192.);
    assert_eq!(saved.attempts.len(), 298);
    assert_eq!(saved.attempts.iter().filter(|a| a.accepted).count(), 290);
    assert!(case.settings.geostatic_aitken);
    assert_eq!(case.settings.tangent_perturbation, 1e-7);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    let parent = hash_json(&saved.last_committed)?;
    assert_eq!(parent, hash_json(&run.last_committed)?);
    let failed = saved.attempts.pop().unwrap();
    assert!(!failed.accepted && failed.committed_state_unchanged_on_rejection);
    assert_eq!(failed.progress_from, saved.progress);
    assert_eq!(failed.progress_to, 2985. / 4096.);
    assert_eq!(
        failed.reason,
        "numerical solve failed: Newton iteration limit; material force residual=3.3796258007767924e-8"
    );
    saved.next_increment = failed.progress_to - failed.progress_from;
    let prefix = hash_json(&saved.attempts)?;
    case.settings.maximum_newton_iterations = 60;
    case.validate()?;
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"source","result":digest,"parent":parent,
        "binary":hash_file(&std::env::current_exe()?)?,"prefix":prefix,
        "mode":mode,"settings":case.settings})
    );
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(1))?;
    assert_eq!(report.attempts.len(), 298);
    assert_eq!(hash_json(&&report.attempts[..297])?, prefix);
    let attempt = report.attempts.last().unwrap();
    assert_eq!(attempt.progress_from, failed.progress_from);
    assert_eq!(attempt.progress_to, failed.progress_to);
    assert_eq!(count, usize::from(attempt.accepted));
    assert!(!report.complete);
    let current = hash_json(&report.last_committed)?;
    if !attempt.accepted {
        assert_eq!(current, parent);
        assert!(attempt.committed_state_unchanged_on_rejection);
    }
    assert_eq!(hash_file(&input)?, digest);
    println!(
        "{}",
        json!({"kind":"outcome","accepted":attempt.accepted,
        "reason":attempt.reason,"state":current,"progress":report.progress,
        "force":attempt.relative_force_residual,"newton":attempt.newton_iterations})
    );
    Ok(())
}
