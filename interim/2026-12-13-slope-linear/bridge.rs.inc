//! R500 branch driver. The original failed job is a frozen, separately identified
//! source, never a checkpoint produced by this executable.
use super::*;
use crate::checkpoint::{Checkpoint, hash_file, hash_json};
use crate::stage_control::{Observer, Progress};
use serde_json::json;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const INPUT: &str = "a130c8afdcdaeb012445ad37cbd5262a21a05f652e70a92362cb45461b336dfb";
const PARENT: &str = "563d09195c89f07ba310c6e88f622177655d4362c0e57df51742a12eb75b6833";
const OLD_BINARY: &str = "ccf7aec2d7b098caca371040dae67b6173398482837a434e5718f314b65a3f92";
const H: f64 = 1. / 4096.;

fn root() -> PathBuf {
    PathBuf::from(std::env::args_os().nth(1).unwrap())
}

struct Trace;
impl Observer for Trace {
    fn stop_requested(&self) -> Result<bool> {
        Ok(Path::new("stop").exists() || root().join("stop").exists())
    }
    fn on_progress(&self, event: &Progress) -> Result<()> {
        println!("{}", serde_json::to_string(event)?);
        Ok(())
    }
}

// Fork at the exact boundary immediately before the failed minimum-step
// trial. Keep both its original bytes and its ledger entry in the evidence.
pub(super) fn origin(model: &Model<'_>) -> Result<geostatic::Report> {
    let path = root().join("incomplete.json");
    assert_eq!(hash_file(&path)?, INPUT);
    let run: Run = serde_json::from_slice(&std::fs::read(&path)?)?;
    assert_eq!(run.provenance.mesh_sha256, hash_json(model.mesh)?);
    assert_eq!(run.provenance.ground_sha256, hash_json(model.ground)?);
    assert_eq!(run.provenance.case_sha256, hash_json(model.case)?);
    assert_eq!(run.provenance.solver_binary_sha256, OLD_BINARY);
    assert_eq!(hash_json(&run.case)?, hash_json(model.case)?);
    assert_eq!(hash_json(&run.ground)?, hash_json(model.ground)?);
    assert!(!run.complete && run.frames.is_empty() && run.attempts.is_empty());
    assert_eq!(hash_json(&run.last_committed)?, PARENT);
    let mut saved = run.geostatic.unwrap();
    assert_eq!(hash_json(&saved.last_committed)?, PARENT);
    assert_eq!(saved.failure_reason, run.failure_reason);
    assert_eq!(saved.progress, 4068. * H);
    assert_eq!(saved.next_increment, H / 2.);
    assert_eq!(saved.attempts.len(), 102);
    assert_eq!(saved.attempts.iter().filter(|a| a.accepted).count(), 94);
    let failed = saved.attempts.pop().unwrap();
    assert!(!failed.accepted && failed.committed_state_unchanged_on_rejection);
    assert_eq!(
        failed.reason,
        "GMRES iteration limit 3000; true residual=6.788986301268769e-10"
    );
    assert_eq!(failed.progress_from, saved.progress);
    assert_eq!(failed.progress_to, saved.progress + H);
    assert_eq!(model.case.settings.minimum_increment, H);
    saved.next_increment = H;
    println!(
        "{}",
        json!({"kind":"origin","file":INPUT,"producer":OLD_BINARY,"state":PARENT,
         "ledger":hash_json(&saved.attempts)?,"original_rejection":failed})
    );
    Ok(saved)
}

pub(super) fn prediction(
    model: &Model<'_>,
    saved: &geostatic::Report,
    target: &Target,
    settings: &Settings,
    secant: Vec<[f64; 3]>,
) -> Result<Vec<[f64; 3]>> {
    assert_eq!(target.progress, saved.progress + H);
    assert_eq!(saved.next_increment, H);
    assert_eq!(settings.relative_force_tolerance, 1e-8);
    assert_eq!(settings.relative_linear_tolerance, 1e-10);
    assert!(settings.geostatic_secant && model.joints.is_none() && target.boundary_factor == 0.);
    let old = &saved.last_committed;
    let dofs = model.dofs(&target.active, settings, 0., None)?;
    assert_eq!(
        (model.point_count, dofs.count, secant.len()),
        (129600, 19320, 9963)
    );
    let mut coords = vec![usize::MAX; dofs.count];
    for (index, terms) in dofs.rows.iter().enumerate() {
        if terms.is_empty() {
            continue;
        }
        assert_eq!(terms.len(), 1);
        let (j, c) = terms[0];
        assert_eq!(c, 1.);
        assert_eq!(coords[j], usize::MAX);
        coords[j] = index;
    }
    assert!(coords.iter().all(|&i| i < 3 * 9963));
    let scale = norm(&target.load).max(1.);
    let mut output = BufWriter::new(std::io::stdout().lock());
    writeln!(
        output,
        "{}",
        json!({"kind":"ready","from":saved.progress,"gravity":target.progress,
         "parent":hash_json(old)?,"scale_kn":scale,"ledger":hash_json(&saved.attempts)?,
         "load":hash_json(&target.load)?,"release":hash_json(&target.release)?})
    )?;
    for &i in &coords {
        output.write_all(&(i as u64).to_le_bytes())?;
    }
    for field in [&old.displacement_m, &secant] {
        for &i in &coords {
            output.write_all(&field[i / 3][i % 3].to_le_bytes())?;
        }
    }
    output.flush()?;
    let mut input = std::io::stdin().lock();
    let mut raw = vec![0u8; 8 * dofs.count];
    for id in 0..512 {
        let mut byte = [0u8];
        input.read_exact(&mut byte)?;
        let mode = byte[0];
        if mode == 0 || Trace.stop_requested()? {
            return Err(Error::Control("branch stopped before trial".into()));
        }
        assert!(matches!(mode, 3..=5));
        input.read_exact(&mut raw)?;
        let mut candidate = old.displacement_m.clone();
        let mut square = 0.;
        for (&i, word) in coords.iter().zip(raw.chunks_exact(8)) {
            let x = f64::from_le_bytes(word.try_into().unwrap());
            square += (x - candidate[i / 3][i % 3]).powi(2);
            candidate[i / 3][i % 3] = x;
        }
        assert!(square <= 0.01_f64.powi(2));
        if let Some(t) = &dofs.transform {
            assert!(
                t.maximum_constraint_error(
                    &candidate.iter().flatten().copied().collect::<Vec<_>>()
                ) <= 1e-10
            );
        }
        let parts = model.predictor_partitions(old, &candidate, &target.active, settings)?;
        let maximum = *parts.iter().max().unwrap();
        assert!((1..=50000).contains(&maximum));
        let options = |tangent| EvaluationMode {
            structures: true,
            anchor_control: None,
            factor: Some(0.),
            tangent,
            partitions: Some(&parts),
        };
        let eval = model.evaluate(
            old,
            &candidate,
            &target.active,
            &dofs,
            settings,
            options(false),
        )?;
        let force = model.reduce(
            &target
                .load
                .iter()
                .zip(&eval.internal)
                .map(|(a, b)| a - b)
                .collect::<Vec<_>>(),
            &dofs,
        );
        let ratio = force.norm() / scale;
        if mode == 5 {
            assert!(ratio <= settings.relative_force_tolerance);
            writeln!(
                output,
                "{}",
                json!({"kind":"predictor","force":ratio,
                "displacement":hash_json(&candidate)?,"used":parts.iter().sum::<usize>(),
                "required_max":maximum,"id":id})
            )?;
            output.flush()?;
            return Ok(candidate);
        }
        writeln!(
            output,
            "{}",
            json!({"kind":"response","mode":mode,"id":id,"gravity":target.progress,
                "scale_kn":scale,"force":ratio,"required_max":maximum,"used":parts.iter().sum::<usize>()})
        )?;
        if mode == 4 {
            let eval = model.evaluate(
                old,
                &candidate,
                &target.active,
                &dofs,
                settings,
                options(true),
            )?;
            let Some(Tangent::Sparse(a)) = eval.tangent else {
                panic!("expected sparse matrix")
            };
            assert_eq!(a.values().len(), 861944);
            for &k in a.row_ptr().iter().chain(a.columns()) {
                output.write_all(&(k as u64).to_le_bytes())?;
            }
            for v in a.values() {
                output.write_all(&v.to_le_bytes())?;
            }
        }
        for v in force.iter() {
            output.write_all(&v.to_le_bytes())?;
        }
        output.flush()?;
    }
    Err(Error::Control("branch predictor budget".into()))
}

fn describe(cp: &Checkpoint, kind: &str, file: &Path) -> Result<()> {
    let r = &cp.run;
    let g = r.geostatic.as_ref().unwrap();
    let last = g.attempts.last().unwrap();
    assert!(last.accepted && last.newton_iterations == Some(0) && last.linear_solves.is_empty());
    assert_eq!(last.reason, "converged_material_force");
    assert!(last.relative_force_residual.unwrap() <= 1e-8);
    assert_eq!(g.progress, last.progress_to);
    assert_eq!(g.progress - last.progress_from, H);
    assert_eq!(g.next_increment, H);
    assert_eq!(g.attempts.len(), 101 + (g.progress / H) as usize - 4068);
    assert_eq!(r.failure_reason.as_deref(), Some("checkpoint_requested"));
    assert!(g.maximum_absolute_engineering_strain_from_seed <= 0.05);
    if !g.complete {
        assert_eq!(hash_json(&r.last_committed)?, hash_json(&g.last_committed)?);
        assert_eq!(
            g.secant_previous.as_ref().unwrap().progress,
            last.progress_from
        );
        g.validate_secant(true)?;
    }
    let secant = g
        .secant_previous
        .as_ref()
        .map(|v| hash_json(&v.displacement_m))
        .transpose()?;
    let s = &g.last_committed;
    println!(
        "{}",
        json!({"kind":kind,"file":hash_file(file)?,"run":cp.run_sha256,"identity":cp.identity,
        "from":last.progress_from,"gravity":g.progress,"next":g.next_increment,"state":hash_json(s)?,
        "displacement":hash_json(&s.displacement_m)?,"material":hash_json(&s.material_states)?,
        "load":hash_json(&s.applied_nodal_load_kn)?,"release":hash_json(&s.geostatic_release_load_kn)?,
        "holding":hash_json(&g.initial_holding_load_kn)?,"strain":g.maximum_absolute_engineering_strain_from_seed,
        "previous_displacement":secant,"ledger":hash_json(&g.attempts)?,
        "prefix":hash_json(&&g.attempts[..g.attempts.len()-1])?,"attempt":last,
        "accepted":g.attempts.iter().filter(|a|a.accepted).count(),"complete":g.complete})
    );
    Ok(())
}

pub fn probe(folder: &Path, mode: &str) -> Result<()> {
    assert!(matches!(mode, "advance" | "verify" | "replay"));
    assert!(!Trace.stop_requested()?);
    let mesh: Mesh = serde_json::from_slice(&std::fs::read(folder.join("mesh.json"))?)?;
    let ground: Ground = serde_json::from_slice(&std::fs::read(folder.join("ground.json"))?)?;
    let case: StageCase = serde_json::from_slice(&std::fs::read(folder.join("case.json"))?)?;
    mesh.validate()?;
    ground.validate()?;
    case.validate()?;
    let previous = std::env::args_os().nth(3).map(PathBuf::from);
    let run = if let Some(file) = previous {
        let saved: Checkpoint = serde_json::from_slice(&std::fs::read(&file)?)?;
        saved.verify(&mesh, &ground, &case)?;
        if mode == "verify" {
            return describe(&saved, "verified", &file);
        }
        describe(&saved, "previous", &file)?;
        assert!(!saved.run.geostatic.as_ref().unwrap().complete);
        resume_limited_observed(&mesh, ground, case, saved.run, Some(1), &Trace)?
    } else {
        assert!(mode != "verify");
        solve_until_observed(&mesh, ground, case, 1, &Trace)?
    };
    let saved = Checkpoint::seal(&mesh, run)?;
    saved.verify(&mesh, &saved.run.ground, &saved.run.case)?;
    if mode == "replay" {
        let expected = PathBuf::from(std::env::var_os("SC_EXPECTED").unwrap());
        let original: Checkpoint = serde_json::from_slice(&std::fs::read(&expected)?)?;
        original.verify(&mesh, &saved.run.ground, &saved.run.case)?;
        assert_eq!(original.run_sha256, saved.run_sha256);
        return describe(&saved, "replayed", &expected);
    }
    let temp = Path::new("pending.json");
    let final_path = Path::new("checkpoint.json");
    let mut file = BufWriter::new(std::fs::File::create_new(temp)?);
    serde_json::to_writer(&mut file, &saved)?;
    file.flush()?;
    file.get_ref().sync_all()?;
    drop(file);
    std::fs::hard_link(temp, final_path)?;
    std::fs::remove_file(temp)?;
    describe(&saved, "sealed", final_path)
}
