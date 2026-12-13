//! Isolated probe of one failed increment. No continuation artifact is produced.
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
    let (order, restart) = match mode {
        "original" => ("natural", 180),
        "long" => ("natural", 300),
        "cm" => ("cm", 180),
        "rcm" => ("rcm", 180),
        _ => panic!("unknown mode"),
    };
    crate::linalg::stall_order::ORDER.set(order).unwrap();
    let trace = Trace(&directory.join("stop"));
    assert!(!trace.stop_requested()?);
    let input = directory.join("incomplete.json");
    let digest = hash_file(&input)?;
    assert_eq!(
        digest,
        "032bd6cd6db5154d0ed9b45c7297b0133eb3ae5716e3e6a740fa394c951ce456"
    );
    let run: Run = serde_json::from_slice(&std::fs::read(&input)?)?;
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    mesh.validate()?;
    run.ground.validate()?;
    run.case.validate()?;
    assert!(!run.complete && run.frames.is_empty() && run.attempts.is_empty());
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&run.case)?, run.provenance.case_sha256);
    let mut case = run.case;
    let mut saved = run.geostatic.unwrap();
    let parent = hash_json(&saved.last_committed)?;
    assert_eq!(hash_json(&run.last_committed)?, parent);
    assert_eq!(saved.failure_reason, run.failure_reason);
    assert_eq!(saved.attempts.len(), 190);
    assert_eq!(saved.attempts.iter().filter(|a| a.accepted).count(), 182);
    assert_eq!(saved.progress, 4017. / 4096.);
    assert_eq!(saved.next_increment, 1. / 8192.);
    assert!(!saved.complete && saved.secant_previous.is_some());
    let last = saved.attempts.pop().unwrap();
    assert!(!last.accepted && last.committed_state_unchanged_on_rejection);
    assert_eq!(last.progress_from, saved.progress);
    assert_eq!(last.progress_to, 4018. / 4096.);
    assert_eq!(
        last.reason,
        "GMRES iteration limit 3000; true residual=9.85542750949053e-10"
    );
    assert_eq!(
        last.progress_to - last.progress_from,
        case.settings.minimum_increment
    );
    saved.next_increment = case.settings.minimum_increment;
    let crate::linalg::LinearSolver::SparseGmresIlu0 { options } = &mut case.settings.linear_solver
    else {
        panic!("expected GMRES")
    };
    assert_eq!(options.restart, 180);
    assert_eq!(options.maximum_iterations, 3000);
    assert!(options.ilut.is_none());
    options.restart = restart;
    case.validate()?;
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"source","parent":parent,"input":digest,"mode":mode,"ordering":order,
         "binary":hash_file(&std::env::current_exe()?)?,"settings":case.settings})
    );
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(1))?;
    assert_eq!(report.attempts.len(), 190);
    let attempt = report.attempts.last().unwrap();
    assert_eq!(attempt.progress_from, last.progress_from);
    assert_eq!(attempt.progress_to, last.progress_to);
    assert_eq!(count, usize::from(attempt.accepted));
    let state = hash_json(&report.last_committed)?;
    if !attempt.accepted {
        assert!(attempt.committed_state_unchanged_on_rejection);
        assert_eq!(state, parent);
    } else {
        let mut out = std::io::BufWriter::new(std::fs::File::create_new(
            directory.join(format!("{mode}-fields.json")),
        )?);
        serde_json::to_writer(&mut out, &report.last_committed)?;
        std::io::Write::flush(&mut out)?;
    }
    assert_eq!(hash_file(&input)?, digest);
    println!(
        "{}",
        json!({"kind":"outcome","state":state,"accepted":attempt.accepted,
        "progress":report.progress,"reason":attempt.reason,"force":attempt.relative_force_residual,"newton":attempt.newton_iterations})
    );
    Ok(())
}
