//! Take one diagnostic step from a retained h9 checkpoint to the h7 load.
//! Output is a field sample and trace. It is not a continuation envelope.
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
    let (generation, digest, inner) = match mode {
        "5" => (
            5,
            "7030275ab77fbabddea48ca411a968a158e9813fc5c23f7e5886a177f538cd14",
            "a7619635c527e5367783b7a2d7d6fab9588a57c04691d5f5a10277cb48d263c8",
        ),
        "33" => (
            33,
            "e1636e2c061a1bfe23838386836e62737c95168b238315f4a7658e72fcf10f7b",
            "595bb57a6619ce0a276eceb4f46ab64dbbc03f11a9308437fe082d88b37edd25",
        ),
        _ => panic!("unexpected generation"),
    };
    let start = (455 + 8 * generation) as f64 / 1024.;
    let target = start + 1. / 1024.;
    let stop = directory.join("../stop");
    let output = directory.join("state.json");
    assert!(!stop.exists() && !output.exists());
    let input = directory.join("recovery-checkpoint-1.json");
    assert_eq!(hash_file(&input)?, digest);
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&input)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.run_sha256, inner);
    assert_eq!(hash_json(&saved.run)?, inner);
    let run = saved.run;
    assert_eq!(saved.identity, run.provenance);
    assert_eq!(
        run.provenance.solver_binary_sha256,
        "927e5f9dc7fcf210730d0615dbdbad5c6921b7a4cf0b3d3bf565ac3f1be3c9f7"
    );
    mesh.validate()?;
    run.case.validate()?;
    run.ground.validate()?;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&run.case)?, run.provenance.case_sha256);
    assert_eq!(run.case.settings.tangent_perturbation, 1e-9);
    assert_eq!(run.case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(run.case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(run.failure_reason.as_deref(), Some("checkpoint_requested"));
    let parent = run.geostatic.expect("geostatic checkpoint");
    assert!(!run.complete && !parent.complete && run.frames.is_empty());
    assert_eq!(parent.progress, start);
    assert_eq!(parent.next_increment, target - start);
    assert_eq!(
        parent.attempts.iter().filter(|a| a.accepted).count(),
        generation * 8
    );
    assert_eq!(parent.attempts.len(), generation * 8 + 5);
    let previous = hash_json(&parent.last_committed)?;
    assert_eq!(previous, hash_json(&run.last_committed)?);
    let observer = Trace(&stop);
    let mut model = Model::new(&mesh, &run.ground, &run.case)?;
    model.observer = Some(&observer);
    println!(
        "{}",
        json!({"kind":"parent","generation":generation,"state":previous,
        "input":digest,"binary":hash_file(&std::env::current_exe()?)?})
    );
    let (report, count) = equilibrate(&model, parent.seed.clone(), Some(parent), Some(1))?;
    assert_eq!(report.attempts.len(), generation * 8 + 6);
    let a = report.attempts.last().unwrap();
    assert_eq!(a.progress_from, start);
    assert_eq!(a.progress_to, target);
    assert_eq!(count, 1);
    assert!(a.accepted && report.progress == target && !report.complete);
    assert_eq!(hash_file(&input)?, digest);
    let bytes = serde_json::to_vec(&report.last_committed)?;
    std::io::Write::write_all(&mut std::fs::File::create_new(&output)?, &bytes)?;
    let hash = hash_file(&output)?;
    assert_eq!(hash, hash_json(&report.last_committed)?);
    println!(
        "{}",
        json!({"kind":"sample","progress":report.progress,
        "state":hash,"newton":a.newton_iterations,"force":a.relative_force_residual})
    );
    Ok(())
}
