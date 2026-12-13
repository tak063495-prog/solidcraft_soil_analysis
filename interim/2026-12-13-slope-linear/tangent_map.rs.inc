        // Continue after the force_lab header (frozen displacement and partition).
        use crate::mc::Return;
        let mut read_direction = || {
            let mut raw = vec![0; dofs.count * 8];
            incoming.read_exact(&mut raw).unwrap();
            let delta = DVector::from_iterator(
                dofs.count,
                raw.chunks_exact(8)
                    .map(|s| f64::from_le_bytes(s.try_into().unwrap())),
            );
            assert!(delta.iter().all(|v| v.is_finite()));
            dofs.rows
                .iter()
                .map(|terms| terms.iter().map(|&(r, c)| c * delta[r]).sum::<f64>())
                .collect::<Vec<_>>()
        };
        let offsets = [read_direction(), read_direction()];
        let left = read_direction();
        let right = read_direction();
        assert_eq!(incoming.read(&mut [0]).unwrap(), 0);
        assert!(self.material_transition_from.is_none() && active.iter().all(|&a| a));
        assert_eq!(settings.tangent_perturbation, 1e-9);
        let mut out = BufWriter::new(std::fs::File::create_new("points.bin")?);
        let mut count = 0;
        for (ei, element) in self.elements.iter().enumerate() {
            if ei % 8 == 0 && std::path::Path::new("stop").exists() {
                return Err(Error::Control("diagnostic stop".into()));
            }
            let mi = self.material_index(&old.element_material_ids, ei)?;
            let soil::Model::MohrCoulomb(model) = &self.material_models[mi] else {
                panic!("MC model required")
            };
            let select = |field: &[f64]| {
                DVector::from_iterator(element.dofs.len(), element.dofs.iter().map(|&i| field[i]))
            };
            let dual = select(&left);
            let primal = select(&right);
            let du = offsets.each_ref().map(|field| {
                DVector::from_iterator(
                    element.dofs.len(),
                    element
                        .dofs
                        .iter()
                        .map(|&i| (u[i / 3][i % 3] + field[i]) - old.displacement_m[i / 3][i % 3]),
                )
            });
            for (qi, q) in element.points.iter().enumerate() {
                let p = element.point_start + qi;
                assert_eq!(p, count);
                count += 1;
                let n = partitions[p];
                let soil::State::MohrCoulomb(base) = &old.material_states[p] else {
                    panic!("MC history required")
                };
                let l = &q.b * &dual;
                let r = &q.b * &primal;
                let w = q.weight_m3;
                for id in [ei, qi, n] {
                    out.write_all(&(id as u64).to_le_bytes())?;
                }
                for v in q.position.iter().chain([&w]) {
                    out.write_all(&v.to_le_bytes())?;
                }
                for change in &du {
                    let strain = -&q.b * change;
                    let de = std::array::from_fn(|i| strain[i]);
                    let (update, d) = model.stress_tangent_partition(base, de, n, 1e-9)?;
                    // Replay each substep to distinguish paths ending on the same face.
                    let mut path = 0u64;
                    let mut s = base.clone();
                    for _ in 0..n {
                        s = model
                            .integrate_partition(&s, de.map(|a| a / n as f64), 1)?
                            .state;
                        let code = match s.last_return {
                            Return::Elastic => 1,
                            Return::ShearFace => 2,
                            Return::CompressionEdge => 3,
                            Return::ExtensionEdge => 4,
                            Return::ShearApex => 5,
                            Return::TensionFace => 6,
                            Return::TensionEdge => 7,
                            Return::TensionApex => 8,
                            Return::Mixed => 9,
                        };
                        path = path * 10 + code;
                    }
                    let stress = |s: &crate::mc::State| {
                        SVector::<f64, 6>::from_row_slice(
                            &s.effective_stress_compression_positive_kpa,
                        )
                    };
                    assert_eq!(stress(&s), stress(&update.state));
                    assert_eq!(s.last_return, update.state.last_return);
                    let changed = |probe: &crate::mc::Update| {
                        probe.state.last_return != s.last_return
                            || probe.plastic_substeps != update.plastic_substeps
                    };
                    let mut crossed = 0u64;
                    for j in 0..6 {
                        for sign in [-1., 1.] {
                            let mut trial = de;
                            trial[j] += sign * 1e-9;
                            crossed +=
                                u64::from(changed(&model.integrate_partition(base, trial, n)?));
                        }
                    }
                    out.write_all(&path.to_le_bytes())?;
                    out.write_all(&crossed.to_le_bytes())?;
                    let mut save = |value: f64| {
                        assert!(value.is_finite());
                        out.write_all(&value.to_le_bytes()).unwrap();
                    };
                    save(w * l.dot(&(d * &r)));
                    for h in [1e-8, 1e-7] {
                        let (_, tensor) = model.stress_tangent_partition(base, de, n, h)?;
                        save(w * l.dot(&(tensor * &r)));
                    }
                    // Both directions use compression-positive strain here.
                    // Subtract stresses before contraction to limit cancellation.
                    for h in [1e-8, 1e-7, 1e-6] {
                        let at = |sign: f64| {
                            let trial = std::array::from_fn(|i| de[i] + sign * h * r[i]);
                            model.integrate_partition(base, trial, n)
                        };
                        save(
                            w * l.dot(&(stress(&at(1.)?.state) - stress(&at(-1.)?.state)))
                                / (2. * h),
                        );
                    }
                }
            }
        }
        assert_eq!(count, 129600);
        out.flush()?;
        return Err(Error::Solve(
            "local stiffness diagnostics complete".to_owned(),
        ));
    }
