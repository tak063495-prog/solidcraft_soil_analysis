//! Private probe for two saved geostatic intervals. Writes no restart envelope.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::cell::RefCell;
use std::path::Path;

struct Secant {
    progress: f64,
    accepted: Vec<[f64; 3]>,
    previous: Option<(f64, Vec<[f64; 3]>)>,
}

impl Secant {
    fn predict(&self, goal: f64) -> Option<Vec<[f64; 3]>> {
        let (before, old) = self.previous.as_ref()?;
        assert!(goal > self.progress && self.progress > *before);
        let scale = (goal - self.progress) / (self.progress - *before);
        assert!(scale <= 1.0);
        Some(
            self.accepted
                .iter()
                .zip(old)
                .map(|(a, b)| std::array::from_fn(|i| a[i] + scale * (a[i] - b[i])))
                .collect(),
        )
    }
}

struct Trace<'a> {
    path: RefCell<Secant>,
    stop: &'a Path,
}

impl Observer for Trace<'_> {
    fn on_progress(&self, event: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(event)?);
        Ok(())
    }

    fn c01_initial_displacement(
        &self,
        stage: usize,
        progress: f64,
    ) -> Result<Option<Vec<[f64; 3]>>> {
        assert_eq!(stage, 0);
        let state = self.path.borrow();
        let guess = state.predict(progress);
        println!(
            "{}",
            json!({"kind":"predictor","previous":state.previous.as_ref().map(|x|x.0),
            "start":state.progress,"goal":progress,"enabled":guess.is_some()})
        );
        Ok(guess)
    }

    fn on_accepted_displacement(&self, stage: usize, progress: f64, u: &[[f64; 3]]) -> Result<()> {
        let mut state = self.path.borrow_mut();
        assert_eq!(stage, 0);
        assert_eq!(u.len(), 9963);
        assert!(progress > state.progress);
        let old = std::mem::replace(&mut state.accepted, u.to_vec());
        state.previous = Some((state.progress, old));
        state.progress = progress;
        Ok(())
    }

    fn stop_requested(&self) -> Result<bool> {
        Ok(self.stop.exists())
    }
}

fn load_slot(dir: &Path, slot: &str) -> Result<(Checkpoint, String)> {
    let meta: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join(slot))?)?;
    let data = dir.join(meta["checkpoint"].as_str().unwrap());
    let hash = hash_file(&data)?;
    assert_eq!(hash, meta["checkpoint_sha256"].as_str().unwrap());
    let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&data)?)?;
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
        "927e5f9dc7fcf210730d0615dbdbad5c6921b7a4cf0b3d3bf565ac3f1be3c9f7"
    );
    Ok((saved, hash))
}

pub fn probe(directory: &Path, mode: &str) -> Result<()> {
    let (start, index) = match mode {
        "early" => (0.4755859375, 37usize),
        "late" => (0.7958984375, 365),
        _ => panic!("unexpected interval"),
    };
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(directory.join("mesh.json"))?)?;
    let (parent, digest) = load_slot(directory, "origin.json")?;
    let run = parent.run;
    let case = run.case;
    mesh.validate()?;
    run.ground.validate()?;
    case.validate()?;
    assert_eq!(hash_json(&mesh)?, run.provenance.mesh_sha256);
    assert_eq!(hash_json(&run.ground)?, run.provenance.ground_sha256);
    assert_eq!(hash_json(&case)?, run.provenance.case_sha256);
    assert_eq!(mesh.nodes.len(), 9963);
    assert_eq!(mesh.tetrahedra.len(), 4800);
    let saved = run.geostatic.unwrap();
    assert!(!saved.complete);
    assert_eq!(saved.progress, start);
    assert_eq!(saved.next_increment, 1. / 1024.);
    assert_eq!(saved.attempts.len(), index);
    assert_eq!(
        saved.attempts.iter().filter(|a| a.accepted).count(),
        index - 5
    );
    assert_eq!(case.settings.tangent_perturbation, 1e-9);
    assert_eq!(case.settings.maximum_newton_iterations, 35);
    assert_eq!(case.settings.relative_force_tolerance, 1e-8);
    assert_eq!(case.settings.relative_linear_tolerance, 1e-10);
    assert_eq!(case.settings.minimum_increment, 1. / 4096.);
    let state = hash_json(&saved.last_committed)?;
    assert_eq!(state, hash_json(&run.last_committed)?);
    let stop = directory.parent().unwrap().join("stop");
    let trace = Trace {
        path: RefCell::new(Secant {
            progress: start,
            accepted: saved.last_committed.displacement_m.clone(),
            previous: None,
        }),
        stop: &stop,
    };
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&trace);
    println!(
        "{}",
        json!({"kind":"source","result":digest,"parent":state,
        "binary":hash_file(&std::env::current_exe()?)?,"mode":mode,"settings":case.settings})
    );
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(8))?;
    let attempts = &report.attempts[index..];
    assert_eq!(count, attempts.iter().filter(|a| a.accepted).count());
    assert!(
        attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    assert_eq!(report.progress, trace.path.borrow().progress);
    assert_eq!(
        report.last_committed.displacement_m,
        trace.path.borrow().accepted
    );
    let (target, target_hash) = load_slot(directory, "target.json")?;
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
    let state = hash_json(&report.last_committed)?;
    let matched = count == 8 && report.progress == end.progress;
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
        json!({"kind":"span_outcome","matched":matched,"accepted":count,"attempts":attempts.len(),
        "state":state,"control":control,"target_sha256":target_hash,"progress":report.progress,
        "reason":report.failure_reason})
    );
    Ok(())
}
