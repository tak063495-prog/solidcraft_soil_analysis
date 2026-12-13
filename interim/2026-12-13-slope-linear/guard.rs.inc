                if repartition {
                    // Evaluate both ends on the same proposed partition. A growth
                    // proposal alone does not change the current Newton path.
                    let probe = |at: &[[f64; 3]]| -> Result<f64> {
                        let state = self.evaluate(
                            old, at, &active, &dofs, settings,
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
                    let base = probe(&u)?;
                    let next = match probe(&candidate) {
                        Ok(r) => Some(r),
                        Err(Error::Material(_)) => None,
                        Err(error) => return Err(error),
                    };
                    let adopt = next.is_some_and(|r| r < base * (1. - 1e-4 * alpha));
                    let changed = partitions.iter().zip(&before_search)
                        .filter(|(a, b)| a > b).count();
                    println!("{}", serde_json::json!({
                        "kind":"partition_probe", "iteration":iteration,
                        "progress":progress, "alpha":alpha, "old_relative":relative,
                        "base_norm":base, "candidate_norm":next, "scale":scale,
                        "adopt":adopt, "changed":changed,
                        "previous_max":before_search.iter().max(),
                        "proposed_max":partitions.iter().max()
                    }));
                    if !adopt {
                        partitions.clone_from(&before_search);
                        repartition = false;
                        alpha *= 0.5;
                        continue;
                    }
