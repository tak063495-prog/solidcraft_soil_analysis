//! Paired local geostatic trials, never a command to resume or publish a job.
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

fn load(dir: &Path, slot: &str) -> Result<(Checkpoint, String)> {
    let meta: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join(slot))?)?;
    let file = dir.join(meta["checkpoint"].as_str().unwrap());
    let digest = hash_file(&file)?;
    assert_eq!(digest, meta["checkpoint_sha256"].as_str().unwrap());
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&file)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.run_sha256, hash_json(&saved.run)?);
    assert_eq!(saved.run_sha256, meta["run_sha256"].as_str().unwrap());
    assert_eq!(saved.identity, saved.run.provenance);
    assert_eq!(
        saved.run.failure_reason.as_deref(),
        Some("checkpoint_requested")
    );
    assert!(!saved.run.complete && saved.run.frames.is_empty());
    assert_eq!(
        saved.identity.solver_binary_sha256,
        "f9a1501170f9a0ff1e0b9c8771a73c33fa9507da6125ee687d639fa7f471cc42"
    );
    Ok((saved, digest))
}

pub fn probe(directory: &Path, mode: &str) -> Result<()> {
    let (start, index) = match mode {
        "passage" => (0.46875, 29usize),
        "middle" => (0.59375, 157usize),
        _ => panic!("unknown interval"),
    };
    let (origin, digest) = load(directory, "origin.json")?;
    let run = origin.run;
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let mut case = run.case;
    mesh.validate()?;
    run.ground.validate()?;
    case.validate()?;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&case)?, run.provenance.case_sha256);
    assert!(case.settings.geostatic_aitken && !case.settings.geostatic_secant);
    assert_eq!(case.settings.tangent_perturbation, 1e-7);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    let old = run.geostatic.unwrap();
    let parent = hash_json(&old.last_committed)?;
    assert_eq!(hash_json(&run.last_committed)?, parent);
    assert_eq!(old.attempts.len(), index);
    assert_eq!(old.attempts.iter().filter(|a| !a.accepted).count(), 5);
    assert!(old.secant_previous.is_none() && !old.complete);
    assert_eq!(old.progress, start);
    assert_eq!(old.next_increment, 1. / 1024.);
    let stop = directory.parent().unwrap().join("stop");
    let trace = Trace(&stop);
    let before = old.last_committed.displacement_m.clone();
    println!(
        "{}",
        json!({"kind":"source","mode":mode,"result":digest,"parent":parent,
        "binary":hash_file(&std::env::current_exe()?)?,"settings":case.settings})
    );
    // Establish an accepted pair at the original settings. Do not synthesize
    // an earlier point or inject a displacement stored by another experiment.
    let (mut state, n) = {
        let mut model = Model::new(&mesh, &run.ground, &case)?;
        model.observer = Some(&trace);
        equilibrate(&model, old.seed.clone(), Some(old), Some(1))?
    };
    assert_eq!(n, 1);
    assert_eq!(state.progress, start + 1. / 1024.);
    assert_eq!(state.attempts.len(), index + 1);
    assert!(!trace.stop_requested()?, "stopped before predictor");
    case.settings.geostatic_secant = true;
    case.validate()?;
    state.secant_previous = Some(geostatic::SecantPoint {
        progress: start,
        displacement_m: before,
    });
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"enabled","progress":state.progress,"settings":case.settings})
    );
    let (report, n) = equilibrate(&model, state.seed.clone(), Some(state), Some(7))?;
    let attempts = &report.attempts[index..];
    assert_eq!(n + 1, attempts.iter().filter(|a| a.accepted).count());
    assert!(
        attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    let (target, checksum) = load(directory, "target.json")?;
    assert_eq!(target.identity, run.provenance);
    let end = target.run.geostatic.as_ref().unwrap();
    assert_eq!(end.progress, start + 8. / 1024.);
    assert_eq!(end.attempts.len(), index + 8);
    assert!(end.attempts[index..].iter().all(|a| a.accepted));
    assert_eq!(
        hash_json(&&end.attempts[..index])?,
        hash_json(&&report.attempts[..index])?
    );
    let control = hash_json(&end.last_committed)?;
    assert_eq!(control, hash_json(&target.run.last_committed)?);
    let final_hash = hash_json(&report.last_committed)?;
    let matched = n == 7 && report.progress == end.progress;
    if matched {
        for (name, data) in [
            ("control-fields.json", &end.last_committed),
            ("candidate-fields.json", &report.last_committed),
        ] {
            let mut file =
                std::io::BufWriter::new(std::fs::File::create_new(directory.join(name))?);
            serde_json::to_writer(&mut file, data)?;
            std::io::Write::flush(&mut file)?;
        }
    }
    println!(
        "{}",
        json!({"kind":"span_outcome","matched":matched,"accepted":n+1,
        "attempts":attempts.len(),"state":final_hash,"control":control,
        "target_sha256":checksum,"progress":report.progress,"reason":report.failure_reason})
    );
    Ok(())
}
