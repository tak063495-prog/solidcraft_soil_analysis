                    // Diagnostic only. A direction computed before a partition
                    // change is a proposal, never an accepted material state.
                    if retain {
                        let evaluate_norm = |point: &[[f64; 3]]| -> Result<f64> {
                            let state = self.evaluate(
                                old,
                                point,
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
                                .zip(&state.internal)
                                .map(|(a, b)| a - b)
                                .collect();
                            Ok(self.reduce(&r, &dofs).norm())
                        };
                        let refreshed = evaluate_norm(&u)?;
                        let eligible = self.predictor_partitions(old, &candidate, &active, settings)?
                            .iter().zip(&partitions).all(|(n, m)| n <= m);
                        assert!(eligible && !relax && alpha > 0. && alpha <= 1.);
                        let trial = match evaluate_norm(&candidate) {
                            Ok(x) if x.is_finite() => Some(x),
                            Err(Error::Control(e)) => return Err(Error::Control(e)),
                            _ => None,
                        };
                        let take = refreshed.is_finite()
                            && refreshed / scale > settings.relative_force_tolerance
                            && trial.is_some_and(|r| r < refreshed.min(reduced.norm()) * (1. - 1e-4 * alpha));
                        println!("{}",serde_json::json!({
                            "kind":"recheck", "iteration":iteration,"progress":progress,
                            "alpha":alpha, "before": relative,"refreshed":refreshed/scale,
                            "trial":trial.map(|r| r/scale),"take":take,
                            "maximum":partitions.iter().max().copied(),
                        }));
                        if take {
                            u = candidate;
                            partition_restart = Some("material_repartition_step");
                            break;
                        }
                    }
