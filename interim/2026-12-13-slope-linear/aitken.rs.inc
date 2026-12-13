            // The original h7 solve keeps every material partition at 1.
            // A relaxed correction may not require a larger integration step.
            assert!(self.joints.is_none() && predictor_index.is_none() && !contact_trust);
            let mut extra_tested = false;
            if let Some((prior, weight)) = last_direction.take() {
                let change = &correction - &prior;
                let p = prior.norm();
                let q = correction.norm();
                let delta2 = change.dot(&change);
                let product = prior.dot(&change);
                let alignment = prior.dot(&correction) / (p * q);
                let factor = (-weight * product / delta2).clamp(1., 8.);
                if p > 0. && q >= 0.5 * p && q < 0.995 * p && alignment >= 0.95
                    && delta2 > 0. && factor > 1.
                {
                    let mut proposed = u.clone();
                    for (g, terms) in dofs.rows.iter().enumerate() {
                        proposed[g / 3][g % 3] +=
                            factor * terms.iter().map(|&(r, c)| c * correction[r]).sum::<f64>();
                    }
                    let required = self.predictor_partitions(old, &proposed, &active, settings)?;
                    let allowed = required.iter().zip(&partitions).all(|(n, m)| n <= m);
                    let merit = if allowed {
                        extra_tested = true;
                        match self.evaluate(old, &proposed, &active, &dofs, settings, mode) {
                            Ok(probe) => {
                                let r: Vec<_> = target.iter().zip(&probe.internal)
                                    .map(|(a,b)| a-b).collect();
                                Some(self.reduce(&r, &dofs).norm())
                            }
                            Err(Error::Material(_)) => None,
                            Err(error) => return Err(error),
                        }
                    } else {
                        None
                    };
                    let adopt = merit.is_some_and(|m| m < reduced.norm() * (1. - 1e-4 * factor));
                    println!("{}", serde_json::json!({
                        "kind":"aitken", "iteration":iteration, "previous_weight":weight,
                        "p":p, "q":q, "delta2":delta2, "product":product, "alignment":alignment,
                        "factor":factor, "allowed":allowed, "adopt":adopt,
                        "scale":scale, "base_norm":reduced.norm(), "candidate_norm":merit
                    }));
                    if adopt {
                        last_direction = Some((correction, factor));
                        u = proposed;
                        continue;
                    }
                }
            }
