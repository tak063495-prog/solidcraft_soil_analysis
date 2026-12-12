    assert_eq!(std::env::var("SC_TEST_ILUT").unwrap(), "drop3_200");
    let (report, count) = equilibrate(&model, saved.seed.clone(), Some(saved), Some(8))?;
    let attempts = &report.attempts[37..];
    assert_eq!(count, attempts.iter().filter(|a| a.accepted).count());
    assert!(
        attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    let target_file = directory.join("recovery-checkpoint-1.json");
    let target_hash = hash_file(&target_file)?;
    assert_eq!(
        target_hash,
        "7030275ab77fbabddea48ca411a968a158e9813fc5c23f7e5886a177f538cd14"
    );
    let target: Checkpoint = serde_json::from_slice(&std::fs::read(&target_file)?)?;
    assert_eq!(target.schema, "soil-fem-checkpoint/1");
    assert_eq!(target.identity, run.provenance);
    assert_eq!(target.run.provenance, run.provenance);
    assert_eq!(target.run_sha256, hash_json(&target.run)?);
    assert_eq!(
        target.run_sha256,
        "a7619635c527e5367783b7a2d7d6fab9588a57c04691d5f5a10277cb48d263c8"
    );
    assert_eq!(
        target.run.failure_reason.as_deref(),
        Some("checkpoint_requested")
    );
    let end = target.run.geostatic.as_ref().expect("geostatic reference");
    assert_eq!(end.progress, 0.4833984375);
    assert_eq!(end.attempts.len(), 45);
    assert!(end.attempts[37..].iter().all(|a| a.accepted));
    assert_eq!(
        hash_json(&&end.attempts[..37])?,
        hash_json(&&report.attempts[..37])?
    );
    let control = hash_json(&end.last_committed)?;
    assert_eq!(control, hash_json(&target.run.last_committed)?);
    let state = hash_json(&report.last_committed)?;
    let matched = count == 8 && report.progress == end.progress;
    // Only field data, without continuation, settings or a restart envelope.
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
    assert_eq!(hash_file(&input)?, digest);
    assert_eq!(hash_file(&target_file)?, target_hash);
    println!(
        "{}",
        json!({"kind":"span_outcome", "matched":matched,"accepted":count,"attempts":attempts.len(),
        "state":state,"control":control,"target_sha256":target_hash,"progress":report.progress,
        "reason":report.failure_reason})
    );
    Ok(())
}
