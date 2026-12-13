    if stage == 0 && progress == 4069. / 4096. {
        use std::io::{BufWriter, Read, Write};
        assert!(secant_seed && self.joints.is_none());
        assert_eq!(
            (dofs.count, u.len(), partitions.len()),
            (19320, 9963, 129600)
        );
        assert_eq!(boundary_factor, 0.);
        assert_eq!(settings.relative_force_tolerance, 1e-8);
        let mut incoming = std::io::stdin().lock();
        let mut number = || -> Result<f64> {
            let mut word = [0; 8];
            incoming.read_exact(&mut word).unwrap();
            let x = f64::from_le_bytes(word);
            assert!(x.is_finite());
            Ok(x)
        };
        for d in u.iter_mut().flatten() {
            *d = number()?;
        }
        let mut word = [0; 8];
        for n in &mut partitions {
            incoming.read_exact(&mut word).unwrap();
            *n = u64::from_le_bytes(word) as usize;
            assert!((1..=8).contains(n));
        }
        assert_eq!(partitions.iter().sum::<usize>(), 135855);
        let physical = self.physical_load(
            stage,
            &active,
            pressure,
            self.case.pressure_on_original_surface_only,
            boundary_factor,
            &old.element_material_ids,
            old.beams.as_ref(),
            old.hydrostatic_water_level_m,
            old.joint_water.as_ref(),
        )?;
        let mut holding = vec![0.; target.len()];
        for (i, h) in holding.iter_mut().enumerate() {
            incoming.read_exact(&mut word).unwrap();
            *h = f64::from_le_bytes(word);
            assert_eq!((1. - progress) * *h, release[i]);
            assert_eq!(physical[i] + release[i], target[i]);
        }
        let mut raw = vec![0u8; dofs.count * 8];
        for id in 0..=512 {
            if std::path::Path::new("stop").exists() {
                return Err(Error::Control("native diagnostic stop".to_string()));
            }
            let mut flag = [0u8];
            incoming.read_exact(&mut flag).unwrap();
            let mode = flag[0];
            if mode == 0 {
                return Err(Error::Solve("native diagnostics complete".to_string()));
            }
            assert!(id < 512 && (1..=5).contains(&mode));
            incoming.read_exact(&mut word).unwrap();
            let g = f64::from_le_bytes(word);
            assert!((4068. / 4096. ..=progress).contains(&g));
            incoming.read_exact(&mut raw).unwrap();
            let delta = DVector::from_iterator(
                dofs.count,
                raw.chunks_exact(8)
                    .map(|part| f64::from_le_bytes(part.try_into().unwrap())),
            );
            assert!(delta.norm() <= 0.01);
            let mut candidate = u.clone();
            for (i, terms) in dofs.rows.iter().enumerate() {
                candidate[i / 3][i % 3] += terms.iter().map(|&(j, c)| c * delta[j]).sum::<f64>();
            }
            if let Some(t) = &dofs.transform {
                assert!(
                    t.maximum_constraint_error(
                        &candidate.iter().flatten().copied().collect::<Vec<_>>()
                    ) <= 1e-10
                );
            }
            let required = self.predictor_partitions(old, &candidate, &active, settings)?;
            let maximum = *required.iter().max().unwrap();
            let shortage = required
                .iter()
                .zip(&partitions)
                .filter(|(n, m)| n > m)
                .count();
            assert_eq!(shortage, 0);
            let use_partitions = if mode <= 2 { &partitions } else { &required };
            let release: Vec<_> = holding.iter().map(|h| (1. - g) * h).collect();
            let load: Vec<_> = physical.iter().zip(&release).map(|(f, h)| f + h).collect();
            let scale = norm(&load).max(1.);
            let options = |tangent| EvaluationMode {
                structures: true,
                anchor_control: anchor_control.as_ref(),
                tangent,
                partitions: Some(use_partitions),
                factor: Some(boundary_factor),
            };
            let evaluation =
                self.evaluate(old, &candidate, &active, &dofs, settings, options(false))?;
            let force = self.reduce(
                &load
                    .iter()
                    .zip(&evaluation.internal)
                    .map(|(a, b)| a - b)
                    .collect::<Vec<_>>(),
                &dofs,
            );
            let relative = force.norm() / scale;
            let trial = if mode == 5 && relative <= settings.relative_force_tolerance {
                assert!(g > 4068. / 4096. && g < progress);
                let result = self.trial_with_predictor(
                    old,
                    Target {
                        joint_water: joint_water.clone(),
                        pore_pressure_kpa: pore_pressure_kpa.clone(),
                        water_level,
                        anchor_control: None,
                        active: active.clone(),
                        load,
                        release,
                        pressure,
                        boundary_factor,
                        stage,
                        progress: g,
                    },
                    settings,
                    true,
                    &mut false,
                    Some(candidate.clone()),
                )?;
                assert_eq!(result.iterations, 0);
                assert_eq!(result.state.displacement_m, candidate);
                assert_eq!(result.residual, relative);
                assert!(result.linear_solves.is_empty());
                Some(result.residual)
            } else {
                None
            };
            let mut output = BufWriter::new(std::io::stdout().lock());
            writeln!(output,"{}",serde_json::json!({"kind":"response","mode":mode,"id":id,"gravity":g,
                "scale_kn":scale,"force":relative,"trial_zero":trial, "required_max":maximum,
                "required":required.iter().sum::<usize>(), "used":use_partitions.iter().sum::<usize>()})).unwrap();
            if mode == 2 || mode == 4 {
                let eval =
                    self.evaluate(old, &candidate, &active, &dofs, settings, options(true))?;
                let Some(Tangent::Sparse(a)) = eval.tangent else {
                    panic!("CSR tangent required")
                };
                assert_eq!(a.values().len(), 861944);
                for &k in a.row_ptr().iter().chain(a.columns()) {
                    output.write_all(&(k as u64).to_le_bytes()).unwrap();
                }
                for v in a.values() {
                    output.write_all(&v.to_le_bytes()).unwrap();
                }
            }
            for v in force.iter() {
                output.write_all(&v.to_le_bytes()).unwrap();
            }
            output.flush().unwrap();
        }
        unreachable!();
    }
