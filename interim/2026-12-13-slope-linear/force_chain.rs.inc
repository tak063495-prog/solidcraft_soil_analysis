{
        use std::io::Read;
        assert!(model.joints.is_none() && global_control.is_none());
        assert_eq!(report.progress, 4068. / 4096.);
        assert_eq!(next, 4069. / 4096.);
        assert_eq!(factor, 0.);
        assert_eq!(settings.relative_force_tolerance, 1e-8);
        assert_eq!(settings.minimum_increment, 1. / 4096.);
        let mut input = std::io::stdin().lock();
        let mut candidates = Vec::new();
        let mut raw = vec![0u8; 9963 * 24];
        for divisor in [256, 128, 112, 96, 64] {
            input.read_exact(&mut raw)?;
            let mut numbers = raw
                .chunks_exact(8)
                .map(|b| f64::from_le_bytes(b.try_into().unwrap()));
            let candidate: Vec<[f64; 3]> = (0..9963)
                .map(|_| std::array::from_fn(|_| numbers.next().unwrap()))
                .collect();
            assert!(candidate.iter().flatten().all(|d| d.is_finite()));
            candidates.push((divisor, candidate));
        }
        let mut more = [0u8; 1];
        assert_eq!(input.read(&mut more)?, 0);
        for chain in [false, true] {
            let mut predecessor: Option<Committed> = None;
            let prior = report.secant_previous.as_ref().unwrap();
            let mut secant = geostatic::SecantPoint {
                progress: prior.progress,
                displacement_m: prior.displacement_m.clone(),
            };
            for (divisor, x) in &candidates {
                if model.stop_requested()? {
                    return Err(Error::Control("chain replay stop".to_string()));
                }
                let g = report.progress + settings.minimum_increment / f64::from(*divisor);
                let last = predecessor.as_ref().unwrap_or(&report.last_committed);
                let base = if predecessor.is_some() {
                    last.stage_progress
                } else {
                    report.progress
                };
                assert!(base < g && g < next);
                let mut request = target.clone();
                request.progress = g;
                request.release = holding.iter().map(|h| (1. - g) * h).collect();
                request.load = physical
                    .iter()
                    .zip(&request.release)
                    .map(|(f, h)| f + h)
                    .collect();
                let scale = norm(&request.load).max(1.);
                let ratio = (g - base) / (base - secant.progress);
                let predicted: Vec<[f64; 3]> = last
                    .displacement_m
                    .iter()
                    .zip(&secant.displacement_m)
                    .map(|(a, b)| std::array::from_fn(|i| a[i] + ratio * (a[i] - b[i])))
                    .collect();
                if predecessor.is_none() {
                    assert_eq!(predicted, report.predict_displacement(g)?.unwrap());
                }
                let force = |u: &[[f64; 3]]| -> Result<f64> {
                    let counts = model.predictor_partitions(last, u, &request.active, &settings)?;
                    assert_eq!(counts.len(), 129600);
                    assert!(counts.iter().all(|n| *n == 1));
                    let evaluated = model.evaluate(
                        last,
                        u,
                        &request.active,
                        &dofs,
                        &settings,
                        EvaluationMode {
                            structures: true,
                            anchor_control: None,
                            tangent: false,
                            partitions: Some(&counts),
                            factor: Some(factor),
                        },
                    )?;
                    let r: Vec<_> = request
                        .load
                        .iter()
                        .zip(&evaluated.internal)
                        .map(|(a, b)| a - b)
                        .collect();
                    Ok(model.reduce(&r, &dofs).norm() / scale)
                };
                let held = force(&last.displacement_m)?;
                let extrapolated = force(&predicted)?;
                let corrected = force(x)?;
                let mut success = None;
                let mut strain = None;
                let mut changed = None;
                let mut updated = None;
                if corrected <= settings.relative_force_tolerance {
                    let reply = model.trial_with_predictor(
                        last,
                        request,
                        &settings,
                        true,
                        &mut false,
                        Some(x.clone()),
                    )?;
                    assert_eq!(reply.iterations, 0);
                    assert_eq!(reply.residual, corrected);
                    assert_eq!(&reply.state.displacement_m, x);
                    assert!(reply.linear_solves.is_empty());
                    let magnitude = model.maximum_physical_strain_from_seed(&reply.state)?;
                    strain = Some(magnitude);
                    changed = Some(
                        reply
                            .state
                            .material_states
                            .iter()
                            .zip(&last.material_states)
                            .filter(|(a, b)| a.plastic_strain() != b.plastic_strain())
                            .count(),
                    );
                    success = Some(magnitude <= cfg.maximum_initial_engineering_strain);
                    updated = Some(reply.state);
                }
                println!(
                    "{}",
                    serde_json::json!({"kind":"path_check","chain":chain,"divisor":divisor,
                "from":base,"gravity":g,"held":held,"secant":extrapolated,"corrected":corrected,
                "strain":strain,"limit":cfg.maximum_initial_engineering_strain,"plastic_points":changed,
                "local_checks":success})
                );
                if chain {
                    if success != Some(true) {
                        break;
                    }
                    secant = geostatic::SecantPoint {
                        progress: base,
                        displacement_m: last.displacement_m.clone(),
                    };
                    predecessor = updated;
                }
            }
        }
        assert_eq!(before, serde_json::to_vec(&report.last_committed)?);
        Err(Error::Solve("local path checks complete".to_owned()))
    }
