//! One diagnostic invocation of the existing geostatic kernel in an isolated
//! source copy. No checkpoint, solver input, or continuation is written.
use super::*;
use crate::checkpoint::{hash_file, hash_json};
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
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let input = directory.join("result.json");
    let digest = hash_file(&input)?;
    let run: Run = serde_json::from_slice(&std::fs::read(&input)?)?;
    mesh.validate()?;
    run.ground.validate()?;
    run.case.validate()?;
    let mut saved = run.geostatic.expect("missing initial equilibrium");
    let mut case = run.case;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&case)?, run.provenance.case_sha256);
    assert_eq!(mesh.nodes.len(), 9963);
    assert_eq!(mesh.tetrahedra.len(), 4800);
    assert!(!run.complete && !saved.complete && run.frames.is_empty());
    assert_eq!(saved.progress, 0.4716796875);
    assert_eq!(saved.attempts.len(), 35);
    assert_eq!(case.settings.tangent_perturbation, 1e-7);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    let parent = hash_json(&saved.last_committed)?;
    assert_eq!(parent, hash_json(&run.last_committed)?);
    let held_out = saved.attempts.pop().unwrap();
    assert!(!held_out.accepted && held_out.committed_state_unchanged_on_rejection);
    assert_eq!(held_out.progress_from, saved.progress);
    assert_eq!(held_out.progress_to, 0.471923828125);
    assert!(held_out.reason.contains("Newton iteration limit;"));
    let width = held_out.progress_to - saved.progress;
    assert_eq!(width, case.settings.minimum_increment);
    assert_eq!(width, 2. * saved.next_increment);
    saved.next_increment = width;
    case.settings.tangent_perturbation = match mode {
        "h7" => 1e-7,
        "h8" => 1e-8,
        "h9" => 1e-9,
        _ => panic!("expected h7, h8 or h9"),
    };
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
    assert_eq!(report.attempts.len(), 35);
    let attempt = report.attempts.last().unwrap();
    assert_eq!(attempt.progress_from, held_out.progress_from);
    assert_eq!(attempt.progress_to, held_out.progress_to);
    assert_eq!(count, usize::from(attempt.accepted));
    assert!(!report.complete);
    let current = hash_json(&report.last_committed)?;
    if !attempt.accepted {
        assert_eq!(current, parent);
        assert!(attempt.committed_state_unchanged_on_rejection);
    }
    if mode == "h7" {
        assert_eq!(hash_json(attempt)?, hash_json(&held_out)?);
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
