//! Read-only diagnostic of one geostatic trial. This module is built only in
//! the experiment directory. No continuation or checkpoint is produced.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::path::Path;

struct Trace;
impl Observer for Trace {
    fn on_progress(&self, event: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(event)?);
        Ok(())
    }
}

pub fn probe(directory: &Path, mode: &str) -> Result<()> {
    assert_eq!(mode, "h9");
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let input = directory.join("recovery-checkpoint-0.json");
    let digest = hash_file(&input)?;
    assert_eq!(
        digest,
        "8c1686f01653fbacf61da18051388a4470c9c6bd875a824f073335cdb9699b6e"
    );
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&input)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.run_sha256, hash_json(&saved.run)?);
    assert_eq!(
        saved.run_sha256,
        "bdcd323208dc641caeebb8fc4f9ab8e3d63fcfb43ed07bf75442ecf1bf56f009"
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
    assert_eq!(saved.progress, 0.4755859375);
    assert_eq!(saved.next_increment, 1. / 1024.);
    assert_eq!(saved.attempts.len(), 37);
    assert_eq!(saved.attempts.iter().filter(|a| a.accepted).count(), 32);
    assert_eq!(case.settings.tangent_perturbation, 1e-9);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    let parent = hash_json(&saved.last_committed)?;
    assert_eq!(parent, hash_json(&run.last_committed)?);
    let held_out = json!({"progress_from":saved.progress, "progress_to":saved.progress + saved.next_increment});
    let crate::linalg::LinearSolver::SparseGmresIlu0 { options } = &mut case.settings.linear_solver
    else {
        panic!("expected GMRES")
    };
    assert!(options.ilut.is_none());
    match std::env::var("SC_TEST_ILUT").unwrap().as_str() {
        "no" => {}
        "drop3_200" => {
            options.ilut = Some(crate::linalg::IlutOptions {
                drop_tolerance: 0.001,
                fill_limit: 200,
            })
        }
        _ => panic!("unplanned setting"),
    }
    case.validate()?;
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&Trace);
    println!(
        "{}",
        json!({"kind":"source", "result":digest, "parent":parent,
        "binary":hash_file(&std::env::current_exe()?)?,
        "mode":mode, "held_out":held_out, "settings":case.settings})
    );
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(1))?;
    assert_eq!(report.attempts.len(), 38);
    let attempt = report.attempts.last().unwrap();
    assert_eq!(attempt.progress_from, 0.4755859375);
    assert_eq!(attempt.progress_to, 0.4765625);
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
