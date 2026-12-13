    if iteration == 6 {
        use std::fs::File;
        use std::io::{BufWriter, Write};
        assert_eq!(progress, 4069. / 4096.);
        assert!(stage == 0 && !relax && self.joints.is_none());
        assert_eq!(linear_solves.len(), 6);
        assert_eq!(partitions.len(), 129600);
        let read = |name| {
            let raw = std::fs::read(name).unwrap();
            assert_eq!(raw.len(), 19320 * 8);
            DVector::from_iterator(
                19320,
                raw.chunks_exact(8).map(|s| {
                    let n = f64::from_le_bytes(s.try_into().unwrap());
                    assert!(n.is_finite());
                    n
                }),
            )
        };
        assert_eq!(reduced, read("load.bin"));
        let x = read("direction.bin");
        let soft = read("along.bin");
        let other = &x - &soft;
        assert!(soft.dot(&other).abs() < 1e-14);
        let linear_error = (matrix.action(&x)? - &reduced).norm() / reduced.norm();
        assert!(linear_error < 1e-8 && linear_error > settings.relative_linear_tolerance);
        let mut point = BufWriter::new(File::create_new("point.bin").unwrap());
        for d in u.iter().flatten() {
            point.write_all(&d.to_le_bytes()).unwrap();
        }
        for n in &partitions {
            point.write_all(&(*n as u64).to_le_bytes()).unwrap();
        }
        point.flush().unwrap();
        let mut rows = BufWriter::new(File::create_new("samples.jsonl").unwrap());
        let mut loads = BufWriter::new(File::create_new("residuals.bin").unwrap());
        let mut samples = vec![("start", 0., 0.)];
        for k in 0..=16 {
            let a = 2f64.powi(-k);
            samples.push(("full", a, a));
            samples.push(("other", a, 0.));
            if k >= 8 {
                samples.push(("along", 0., a));
                samples.push(("opposite", 0., -a));
            }
        }
        for k in [0, 1, 2, 3] {
            for j in [9, 11, 13, 15] {
                for sign in [-1., 1.] {
                    samples.push(("mixed", 2f64.powi(-k), sign * 2f64.powi(-j)));
                }
            }
        }
        for (id, (name, a, b)) in samples.into_iter().enumerate() {
            if std::path::Path::new("stop").exists() {
                return Err(Error::Control("probe stop".to_owned()));
            }
            let delta = if a == b {
                &x * a
            } else {
                &other * a + &soft * b
            };
            let mut candidate = u.clone();
            for (g, terms) in dofs.rows.iter().enumerate() {
                candidate[g / 3][g % 3] += terms.iter().map(|&(r, c)| c * delta[r]).sum::<f64>();
            }
            let required = self.predictor_partitions(old, &candidate, &active, settings)?;
            let shortage = required
                .iter()
                .zip(&partitions)
                .filter(|(n, m)| n > m)
                .count();
            let value = if shortage == 0 {
                let at = self.evaluate(
                    old,
                    &candidate,
                    &active,
                    &dofs,
                    settings,
                    EvaluationMode {
                        structures: true,
                        anchor_control: anchor_control.as_ref(),
                        tangent: false,
                        partitions: Some(&partitions),
                        factor: Some(boundary_factor),
                    },
                )?;
                let r: Vec<_> = target
                    .iter()
                    .zip(&at.internal)
                    .map(|(t, f)| t - f)
                    .collect();
                let force = self.reduce(&r, &dofs);
                if id == 0 {
                    assert_eq!(force, reduced);
                }
                for v in force.iter() {
                    assert!(v.is_finite());
                    loads.write_all(&v.to_le_bytes()).unwrap();
                }
                Some(force.norm() / scale)
            } else {
                None
            };
            writeln!(
                rows,
                "{}",
                serde_json::json!({
                    "id":id,"name":name,"other":a,"along":b,"norm_m":delta.norm(),
                    "shortage":shortage,"required_max":required.iter().max(),
                    "scale_kn":scale,"force":value,"linear_error":linear_error
                })
            )
            .unwrap();
        }
        rows.flush().unwrap();
        loads.flush().unwrap();
        return Err(Error::Solve("force projection complete".to_owned()));
    }
