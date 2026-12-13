    let crate::linalg::LinearSolver::SparseGmresIlu0 { options } = &case.settings.linear_solver
    else {
        panic!("expected original ILU(0)")
    };
    assert!(options.ilut.is_none());
    let multiplier = factor();
    let target_file = directory.join("recovery-checkpoint-0.json");
    let target_hash = hash_file(&target_file)?;
    assert_eq!(target_hash, "TARGET_HASH");
    let target: Checkpoint = serde_json::from_slice(&std::fs::read(&target_file)?)?;
    assert_eq!(target.schema, "soil-fem-checkpoint/1");
    assert_eq!(target.identity, run.provenance);
    assert_eq!(target.run.provenance, run.provenance);
    assert_eq!(target.run_sha256, hash_json(&target.run)?);
    assert_eq!(target.run_sha256, "TARGET_RUN");
    assert_eq!(target.run.failure_reason.as_deref(), Some("checkpoint_requested"));
    let end = target.run.geostatic.as_ref().expect("geostatic reference");
    assert_eq!(end.progress, 0.5693359375);
    assert_eq!(end.attempts.len(), 133);
    assert_eq!(hash_json(&&end.attempts[..125])?, hash_json(&saved.attempts)?);
    assert!(end.attempts[125..].iter().enumerate().all(|(i, a)|
        a.accepted && a.progress_from == saved.progress + i as f64 / 1024.
                   && a.progress_to == saved.progress + (i + 1) as f64 / 1024.));
    let control = hash_json(&end.last_committed)?;
    assert_eq!(control, hash_json(&target.run.last_committed)?);
    let mut model = Model::new(&mesh, &run.ground, &case)?;
    model.observer = Some(&Trace);
    println!(
        "{}",
        json!({"kind":"source","result":digest,"parent":parent,"factor":multiplier,
        "binary":hash_file(&std::env::current_exe()?)?, "settings":case.settings})
    );
    let steps = 8 / multiplier;
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(steps))?;
    let attempts = &report.attempts[125..];
    assert_eq!(count, attempts.iter().filter(|a| a.accepted).count());
    assert!(!attempts.is_empty() && attempts.len() <= steps);
    for (i, a) in attempts.iter().enumerate() {
        assert_eq!(a.progress_from, 0.5615234375 + (i * multiplier) as f64 / 1024.);
        assert_eq!(a.progress_to, 0.5615234375 + ((i+1) * multiplier) as f64 / 1024.);
        assert!(a.accepted || (i + 1 == attempts.len() && a.committed_state_unchanged_on_rejection));
    }
    let state = hash_json(&report.last_committed)?;
    if count == 0 {
        assert_eq!(state, parent);
    }
    let matched = count == steps && report.progress == end.progress;
    // A rejected trial must never produce endpoint fields.
    if matched {
        let dst = directory.join(format!("x{multiplier}"));
        std::fs::create_dir(&dst)?;
        for (name, data) in [
            ("control-fields.json", &end.last_committed),
            ("candidate-fields.json", &report.last_committed),
        ] {
            let mut file = std::io::BufWriter::new(std::fs::File::create_new(dst.join(name))?);
            serde_json::to_writer(&mut file, data)?;
            std::io::Write::flush(&mut file)?;
        }
    }
    assert_eq!(hash_file(&input)?, digest);
    assert_eq!(hash_file(&target_file)?, target_hash);
    println!(
        "{}",
        json!({"kind":"growth_outcome", "matched":matched,"accepted":count,
        "attempts":attempts.len(),"state":state,"control":control,"target_sha256":target_hash,
        "progress":report.progress,"reason":report.failure_reason})
    );
    Ok(())
}

pub(super) fn factor() -> usize {
    match std::env::var("SC_GROWTH").unwrap().as_str() {
        "x2" => 2,
        "x4" => 4,
        "x8" => 8,
        _ => panic!("unexpected multiplier"),
    }
}
