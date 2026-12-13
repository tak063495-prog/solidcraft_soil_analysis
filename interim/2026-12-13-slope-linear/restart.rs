//! Read-only diagnostic of one geostatic trial. This module is built only in
//! the experiment directory. No continuation or checkpoint is produced.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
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
    let restart = match mode {
        "r60" => 60,
        "r120" => 120,
        "r180" => 180,
        _ => panic!("unplanned restart"),
    };
    let trace = Trace(&directory.join("stop"));
    assert!(!trace.stop_requested()?);
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let input = directory.join("recovery-checkpoint-0.json");
    let digest = hash_file(&input)?;
    assert_eq!(
        digest,
        "fd9dbd827be077975d51bfe00c6f81b4befb6248db121ed41d76d20441a18ebd"
    );
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&input)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.run_sha256, hash_json(&saved.run)?);
    assert_eq!(
        saved.run_sha256,
        "4427a6c858f70b15b21eb415ee2e56f7e155a3d9eaca9f0c732cd698b6c5493d"
    );
    assert_eq!(saved.identity, saved.run.provenance);
    assert_eq!(
        saved.identity.solver_binary_sha256,
        "927e5f9dc7fcf210730d0615dbdbad5c6921b7a4cf0b3d3bf565ac3f1be3c9f7"
    );
    let run = saved.run;
    mesh.validate()?;
    run.ground.validate()?;
    run.case.validate()?;
    assert_eq!(run.failure_reason.as_deref(), Some("checkpoint_requested"));
    let saved = run.geostatic.expect("missing initial equilibrium");
    let mut case = run.case;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&case)?, run.provenance.case_sha256);
    assert_eq!(mesh.nodes.len(), 9963);
    assert_eq!(mesh.tetrahedra.len(), 4800);
    assert!(!run.complete && !saved.complete && run.frames.is_empty());
    assert_eq!(saved.progress, 3926. / 4096.);
    assert_eq!(saved.next_increment, 1. / 4096.);
    assert_eq!(saved.attempts.len(), 535);
    assert_eq!(saved.attempts.iter().filter(|a| a.accepted).count(), 528);
    assert_eq!(case.settings.tangent_perturbation, 1e-9);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    let parent = hash_json(&saved.last_committed)?;
    assert_eq!(parent, hash_json(&run.last_committed)?);
    if restart == 60 {
        let result = directory.join("incomplete.json");
        assert_eq!(
            hash_file(&result)?,
            "1be560104f395a303e05e265ee003eb7e24c0936d8707b7be2a88410605e2a46"
        );
        let failed: Run = serde_json::from_slice(&std::fs::read(&result)?)?;
        assert_eq!(failed.provenance, run.provenance);
        assert!(!failed.complete && failed.frames.is_empty());
        assert_eq!(hash_json(&failed.last_committed)?, parent);
        let terminal = failed.geostatic.unwrap();
        assert_eq!(terminal.progress, saved.progress);
        assert_eq!(hash_json(&terminal.last_committed)?, parent);
        assert_eq!(terminal.attempts.len(), saved.attempts.len() + 1);
        assert_eq!(
            hash_json(&&terminal.attempts[..535])?,
            hash_json(&saved.attempts)?
        );
        let last = terminal.attempts.last().unwrap();
        assert!(!last.accepted && last.committed_state_unchanged_on_rejection);
        assert_eq!(last.progress_from, saved.progress);
        assert_eq!(last.progress_to, saved.progress + saved.next_increment);
        assert_eq!(
            last.reason,
            "GMRES iteration limit 3000; true residual=1.394839507845043e-10"
        );
    }
    let held_out = json!({"progress_from":saved.progress, "progress_to":saved.progress + saved.next_increment});
    let crate::linalg::LinearSolver::SparseGmresIlu0 { options } = &mut case.settings.linear_solver
    else {
        panic!("expected GMRES")
    };
    assert!(options.ilut.is_none());
    assert_eq!(options.restart, 60);
    assert_eq!(options.maximum_iterations, 3000);
    assert_eq!(options.pivot_tolerance, 1e-14);
    options.restart = restart;
    case.validate()?;
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"source", "result":digest, "parent":parent,
        "binary":hash_file(&std::env::current_exe()?)?,
        "mode":"h9", "held_out":held_out, "settings":case.settings})
    );
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(1))?;
    assert_eq!(report.attempts.len(), 536);
    let attempt = report.attempts.last().unwrap();
    assert_eq!(attempt.progress_from, 3926. / 4096.);
    assert_eq!(attempt.progress_to, 3927. / 4096.);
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
        json!({"kind":"outcome", "accepted":attempt.accepted,
        "reason":attempt.reason, "state":current, "progress":report.progress,
        "force":attempt.relative_force_residual, "newton":attempt.newton_iterations})
    );
    Ok(())
}
