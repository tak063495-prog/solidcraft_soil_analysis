    if stage == 0 {
        use std::io::{BufWriter, Read, Write};
        assert!(secant_seed && self.joints.is_none());
        assert_eq!(progress, 4069. / 4096.);
        assert_eq!(
            (dofs.count, u.len(), partitions.len()),
            (19320, 9963, 129600)
        );
        let mut incoming = std::io::stdin().lock();
        let mut bytes = vec![0; u.len() * 24 + partitions.len() * 8];
        incoming.read_exact(&mut bytes).unwrap();
        let mut words = bytes.chunks_exact(8);
        for d in u.iter_mut().flatten() {
            *d = f64::from_le_bytes(words.next().unwrap().try_into().unwrap());
            assert!(d.is_finite());
        }
        for n in &mut partitions {
            *n = u64::from_le_bytes(words.next().unwrap().try_into().unwrap()) as usize;
            assert!((1..=8).contains(n));
        }
        assert_eq!(partitions.iter().sum::<usize>(), 135855);
        assert!(words.next().is_none());
        let command = || -> Result<()> {
            if std::path::Path::new("stop").exists() {
                return Err(Error::Control("diagnostic stop".to_string()));
            }
            Ok(())
        };
        let mut offset = vec![0u8; dofs.count * 8];
        for id in 0..=512 {
            command()?;
            let mut flag = [0u8];
            incoming.read_exact(&mut flag).unwrap();
            if flag[0] == 0 {
                return Err(Error::Solve("predictor diagnostics complete".to_owned()));
            }
            assert!(id < 512 && matches!(flag[0], 1 | 2));
            let tangent = flag[0] == 2;
            incoming.read_exact(&mut offset).unwrap();
            let delta = DVector::from_iterator(
                dofs.count,
                offset
                    .chunks_exact(8)
                    .map(|s| f64::from_le_bytes(s.try_into().unwrap())),
            );
            assert!(delta.norm() <= 0.01);
            if id == 0 {
                assert!(tangent && delta.amax() == 0.);
            }
            let mut candidate = u.clone();
            for (g, terms) in dofs.rows.iter().enumerate() {
                candidate[g / 3][g % 3] += terms.iter().map(|&(r, c)| c * delta[r]).sum::<f64>();
            }
            if let Some(t) = &dofs.transform {
                assert!(
                    t.maximum_constraint_error(
                        &candidate.iter().flatten().copied().collect::<Vec<_>>()
                    ) <= 1e-10
                );
            }
            let required = self.predictor_partitions(old, &candidate, &active, settings)?;
            let shortage = required
                .iter()
                .zip(&partitions)
                .filter(|(n, m)| n > m)
                .count();
            let mut relative = None;
            if shortage == 0 {
                let options = |tangent| EvaluationMode {
                    structures: true,
                    anchor_control: anchor_control.as_ref(),
                    tangent,
                    partitions: Some(&partitions),
                    factor: Some(boundary_factor),
                };
                let evaluation =
                    self.evaluate(old, &candidate, &active, &dofs, settings, options(false))?;
                let residual: Vec<_> = target
                    .iter()
                    .zip(&evaluation.internal)
                    .map(|(a, b)| a - b)
                    .collect();
                let force = self.reduce(&residual, &dofs);
                let mut output = BufWriter::new(std::io::stdout().lock());
                let value = force.norm() / scale;
                assert!(value.is_finite());
                let stiffness = if tangent {
                    let eval =
                        self.evaluate(old, &candidate, &active, &dofs, settings, options(true))?;
                    let Some(Tangent::Sparse(a)) = eval.tangent else {
                        panic!("CSR tangent required")
                    };
                    assert_eq!(a.values().len(), 861944);
                    Some(a)
                } else {
                    None
                };
                relative = Some(value);
                writeln!(output,"{}",serde_json::json!({"kind":"response","id":id,"tangent":tangent,"scale_kn":scale,"shortage":0,"force":relative})).unwrap();
                if let Some(a) = stiffness {
                    for &k in a.row_ptr().iter().chain(a.columns()) {
                        output.write_all(&(k as u64).to_le_bytes()).unwrap();
                    }
                    for value in a.values() {
                        assert!(value.is_finite());
                        output.write_all(&value.to_le_bytes()).unwrap();
                    }
                }
                for value in force.iter() {
                    output.write_all(&value.to_le_bytes()).unwrap();
                }
                output.flush().unwrap();
            } else {
                println!(
                    "{}",
                    serde_json::json!({"kind":"response","id":id,"tangent":tangent,"scale_kn":scale,"shortage":shortage,"force":relative})
                );
                std::io::stdout().flush().unwrap();
            }
        }
        unreachable!();
    }
