//! Compare accepted load coordinates on the original 1,200-element slope.
//! This experiment writes endpoint fields only, never a restartable result.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::path::Path;

struct Ledger<'a>(&'a Path);

impl Observer for Ledger<'_> {
    fn on_progress(&self, row: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(row)?);
        Ok(())
    }
    fn stop_requested(&self) -> Result<bool> {
        Ok(self.0.exists())
    }
}

pub fn probe(dir: &Path, mode: &str) -> Result<()> {
    assert_eq!(mode, "matched");
    let input = dir.join("recovery-checkpoint-0.json");
    let sha = hash_file(&input)?;
    assert_eq!(
        sha,
        "ec8a89bbfcb4b664e846de4ec7313d98e405585063d1d6c8af56040b6838b0e3"
    );
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&input)?)?;
    assert_eq!(saved.schema, "soil-fem-checkpoint/1");
    assert_eq!(saved.run_sha256, hash_json(&saved.run)?);
    assert_eq!(
        saved.run_sha256,
        "bf34768c0b2aeada460e558857461be921ec92516fe8a1f078670f73aa898677"
    );
    let run = saved.run;
    assert_eq!(run.provenance, saved.identity);
    assert_eq!(run.failure_reason.as_deref(), Some("checkpoint_requested"));
    assert!(!run.complete && run.frames.is_empty());
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(dir.join("mesh.json"))?)?;
    let case = &run.case;
    mesh.validate()?;
    run.ground.validate()?;
    case.validate()?;
    assert_eq!(hash_json(&mesh)?, saved.identity.mesh_sha256);
    assert_eq!(hash_json(case)?, saved.identity.case_sha256);
    assert_eq!(hash_json(&run.ground)?, saved.identity.ground_sha256);
    assert!(case.settings.geostatic_secant && !case.settings.geostatic_aitken);
    let g = run.geostatic.unwrap();
    assert_eq!(g.progress, 121. / 128.);
    assert_eq!(g.next_increment, 1. / 128.);
    assert_eq!(g.attempts.len(), 34);
    assert_eq!(g.attempts.iter().filter(|a| a.accepted).count(), 32);
    assert_eq!(
        hash_json(&run.last_committed)?,
        hash_json(&g.last_committed)?
    );
    let stop = dir.join("stop");
    let log = Ledger(&stop);
    let mut model = Model::new(&mesh, &run.ground, case)?;
    model.observer = Some(&log);
    println!(
        "{}",
        json!({"kind":"origin","checkpoint":sha,"progress":g.progress,
        "settings":case.settings,"binary":hash_file(&std::env::current_exe()?)?})
    );
    let (report, n) = equilibrate(&model, g.seed.clone(), Some(g), None)?;
    assert!(
        report
            .attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    assert_eq!(
        report.attempts.iter().filter(|a| a.accepted).count(),
        n + 32
    );
    let endpoint = hash_json(&report.last_committed)?;
    if report.complete {
        assert!(report.secant_previous.is_none());
        let mut f = std::io::BufWriter::new(std::fs::File::create_new(dir.join("endpoint.json"))?);
        serde_json::to_writer(&mut f, &report.last_committed)?;
        std::io::Write::flush(&mut f)?;
    }
    println!(
        "{}",
        json!({"kind":"outcome","accepted":n,"attempts":report.attempts.len()-34,
        "complete":report.complete,"progress":report.progress,"reason":report.failure_reason,
        "endpoint":endpoint,"physical":report.final_relative_physical_force_residual})
    );
    Ok(())
}
