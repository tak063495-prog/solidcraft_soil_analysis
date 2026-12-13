                    // Keep only the current displacement, never the untested candidate
                    // or its material state. The next iteration evaluates from old.
                    let required = self.predictor_partitions(old, &u, &active, settings)?;
                    let retain = required.iter().zip(&partitions).all(|(n,m)| n <= m);
                    println!("{}", serde_json::json!({"kind":"partition_restart",
                        "iteration":iteration,"progress":progress,"alpha":alpha,
                        "previous_relative":relative,"retain":retain,
                        "maximum_required":required.iter().max(),
                        "maximum_proposed":partitions.iter().max()}));
                    if !retain {
                        u = constrained_start.clone();
                    }
