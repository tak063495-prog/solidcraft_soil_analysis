// This suffix runs inside the same Rust stage module as the single-step
// driver. Only free displacements are read. All physics and acceptance
// decisions are recomputed from the original branch point.
    let index = (target.progress / H) as usize;
    assert!((4069..=4096).contains(&index));
    let path = Path::new("predictions").join(format!("{index}.bin"));
    let raw = std::fs::read(&path)?;
    assert_eq!(raw.len(), dofs.count * 8);
    let mut candidate = old.displacement_m.clone();
    let mut norm2 = 0.;
    for (&i, word) in coords.iter().zip(raw.chunks_exact(8)) {
        let x = f64::from_le_bytes(word.try_into().unwrap());
        norm2 += (x - candidate[i/3][i%3]).powi(2);
        candidate[i/3][i%3] = x;
    }
    assert!(norm2 <= 0.01_f64.powi(2));
    println!("{}",json!({
        "kind":"proposal","index":index,"predictor":hash_file(&path)?,
        "displacement":hash_json(&candidate)?,"parent":hash_json(old)?,
        "prefix":hash_json(&saved.attempts)?,"load":hash_json(&target.load)?,
        "release":hash_json(&target.release)?
    }));
    Ok(candidate)
}

pub fn probe(folder:&Path, mode:&str)->Result<()> {
    let through=mode.parse::<usize>().expect("gravity numerator");
    assert!((4069..=4096).contains(&through));
    assert!(!Trace.stop_requested()?);
    let mesh:Mesh=serde_json::from_slice(&std::fs::read(folder.join("mesh.json"))?)?;
    let ground:Ground=serde_json::from_slice(&std::fs::read(folder.join("ground.json"))?)?;
    let case:StageCase=serde_json::from_slice(&std::fs::read(folder.join("case.json"))?)?;
    mesh.validate()?;
    ground.validate()?;
    case.validate()?;
    let run=if through==4096 {
        solve_observed(&mesh,ground,case,&Trace)?
    } else {
        solve_until_observed(&mesh,ground,case,through-4068,&Trace)?
    };
    let report=run.geostatic.as_ref().unwrap();
    assert_eq!(report.progress,through as f64*H);
    assert_eq!(report.attempts.len(),101+through-4068);
    assert!(report.maximum_absolute_engineering_strain_from_seed<=0.05);
    let endpoint=through==4096;
    assert_eq!(report.complete,endpoint);
    assert_eq!(run.complete,endpoint);
    if endpoint {
        assert!(report.final_relative_physical_force_residual.unwrap()<=1e-8);
        assert_eq!(run.frames.len(),2);
        assert_eq!(run.attempts.len(),1);
        assert!(run.attempts[0].accepted);
        assert!(run.failure_reason.is_none());
    } else {
        assert_eq!(run.failure_reason.as_deref(),Some("checkpoint_requested"));
        assert!(run.frames.is_empty() && run.attempts.is_empty());
    }
    println!("{}",json!({"kind":"recomputed","progress":report.progress,
        "state":hash_json(&report.last_committed)?,"ledger":hash_json(&report.attempts)?,
        "identity":run.provenance,"strain":report.maximum_absolute_engineering_strain_from_seed,
        "physical":report.final_relative_physical_force_residual,"complete":run.complete}));
    if endpoint {
        let temp=Path::new("pending.json");
        let path=Path::new("result.json");
        let mut file=BufWriter::new(std::fs::File::create_new(temp)?);
        serde_json::to_writer(&mut file,&run)?;
        file.flush()?;
        file.get_ref().sync_all()?;
        drop(file);
        std::fs::hard_link(temp,path)?;
        std::fs::remove_file(temp)?;
        println!("{}",json!({"kind":"held","file":hash_file(path)?}));
    }
    Ok(())
}
