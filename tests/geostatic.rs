use soil_fem_3d::{
    Result,
    checkpoint::{self, Checkpoint},
    geostatic::{self, PointSeed, Seed},
    ground::Ground,
    mesh::Mesh,
    stages::{self, StageCase},
};

fn fixture(mcc: bool, quadratic: bool) -> Result<(Mesh, Ground, StageCase)> {
    let mut mesh: Mesh = serde_json::from_str(include_str!("../examples/mc-column-mesh.json"))?;
    let top = soil_fem_3d::boundary::surface_owners(&mesh)
        .into_iter()
        .filter(|(face, owners)| owners.len() == 1 && face.iter().all(|&i| mesh.nodes[i][2] == 1.))
        .map(|(face, _)| face)
        .collect();
    mesh.face_sets.insert("top".into(), top);
    let ground: Ground = serde_json::from_str(if mcc {
        include_str!("../examples/ground-geostatic-mcc-column.json")
    } else {
        include_str!("../examples/ground-geostatic-mc-column.json")
    })?;
    let case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-geostatic-column.json"))?;
    Ok((
        if quadratic {
            mesh.elevate_straight()?
        } else {
            mesh
        },
        ground,
        case,
    ))
}

#[test]
fn mc_and_mcc_form_plastic_geostatic_history_and_keep_a_separate_construction_reference()
-> Result<()> {
    for mcc in [false, true] {
        let (mesh, ground, case) = fixture(mcc, true)?;
        let run = stages::solve(&mesh, ground, case)?;
        assert!(run.complete, "{:?}", run.failure_reason);
        assert_eq!(run.schema, "soil-fem-stage-result/4");
        let g = run.geostatic.as_ref().unwrap();
        assert!(g.complete && g.final_relative_physical_force_residual.unwrap() < 1e-9);
        assert!(
            g.last_committed
                .material_states
                .iter()
                .any(|p| p.plastic_strain().iter().any(|v| v.abs() > 1e-7))
        );
        if mcc {
            assert!(
                g.last_committed.material_states.iter().any(|p| p
                    .as_mcc()
                    .unwrap()
                    .preconsolidation_pressure_kpa
                    > 140.01)
            );
        }
        assert!(
            run.reference_displacement_m
                .iter()
                .flatten()
                .any(|v| v.abs() > 1e-5)
        );
        assert!(
            run.frames[0]
                .maximum_absolute_engineering_strain_from_k0
                .is_none()
        );
        assert!(
            run.frames[0]
                .maximum_absolute_engineering_strain_from_seed
                .unwrap()
                > 1e-5
        );
        assert_eq!(
            run.frames[0].maximum_absolute_engineering_strain_from_initial_equilibrium,
            Some(0.)
        );
        assert_eq!(
            run.frames[0].monitors["surface"].mean_displacement_z_m,
            Some(0.)
        );
        let last = &run.last_committed;
        let nodes = &mesh.node_sets["top"];
        let expected = nodes
            .iter()
            .map(|&n| last.displacement_m[n][2] - run.reference_displacement_m[n][2])
            .sum::<f64>()
            / nodes.len() as f64;
        assert!(
            (run.frames.last().unwrap().monitors["surface"]
                .mean_displacement_z_m
                .unwrap()
                - expected)
                .abs()
                < 1e-14
        );
        assert!(g.attempts.iter().any(|a| !a.accepted
            && a.rejected_trial_plastic_changed
            && a.committed_state_unchanged_on_rejection));
    }
    Ok(())
}
#[test]
fn geostatic_partial_boundary_and_construction_checkpoints_restore_identically() -> Result<()> {
    let (mesh, ground, case) = fixture(true, false)?;
    let full = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(full.complete, "{:?}", full.failure_reason);
    let accepted_geo = full
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .filter(|a| a.accepted)
        .count();
    for count in [1, accepted_geo, accepted_geo + 1] {
        let saved = stages::solve_until(&mesh, ground.clone(), case.clone(), count)?;
        assert!(!saved.complete);
        let sealed = Checkpoint::seal(&mesh, saved)?;
        let encoded = serde_json::to_vec(&sealed)?;
        let cp: Checkpoint = serde_json::from_slice(&encoded)?;
        if count == 1 {
            let mut tampered: Checkpoint = serde_json::from_slice(&encoded)?;
            tampered
                .run
                .geostatic
                .as_mut()
                .unwrap()
                .initial_holding_load_kn[0] += 1.;
            tampered.run_sha256 = checkpoint::hash_json(&tampered.run)?;
            assert!(
                tampered
                    .resume(&mesh, ground.clone(), case.clone(), None)
                    .is_err()
            );
        }
        let resumed = cp.resume(&mesh, ground.clone(), case.clone(), None)?;
        assert!(resumed.complete, "{:?}", resumed.failure_reason);
        assert_eq!(
            serde_json::to_vec(&full.last_committed)?,
            serde_json::to_vec(&resumed.last_committed)?
        );
        assert_eq!(
            serde_json::to_vec(&full.frames)?,
            serde_json::to_vec(&resumed.frames)?
        );
        let normalize = |mut value: serde_json::Value| {
            for attempt in value["attempts"].as_array_mut().unwrap() {
                for linear in attempt["linear_solves"].as_array_mut().unwrap() {
                    linear["elapsed_seconds"] = serde_json::json!(0.);
                }
            }
            value
        };
        // Wall-clock timings are observations, not deterministic histories.
        assert!(
            normalize(serde_json::to_value(&full.geostatic)?)
                == normalize(serde_json::to_value(&resumed.geostatic)?),
            "geostatic state/path differs at checkpoint {count}"
        );
    }
    Ok(())
}
#[test]
fn integration_point_seed_import_checks_mesh_position_material_and_body_mapping() -> Result<()> {
    let (mesh, mut ground, _) = fixture(true, true)?;
    let states = geostatic::states(&mesh, &ground)?;
    let layout = mesh.integration_layout()?;
    let points = layout
        .iter()
        .zip(states.clone())
        .map(|(q, state)| PointSeed {
            element_index: q.element_index,
            local_index: q.local_index,
            position_m: q.position_m,
            material_id: mesh.material_ids[q.element_index],
            state,
        })
        .collect();
    ground.initialization.geostatic.as_mut().unwrap().seed = Seed::IntegrationPoints {
        mesh_sha256: checkpoint::hash_json(&mesh)?,
        points,
    };
    assert_eq!(
        serde_json::to_vec(&states)?,
        serde_json::to_vec(&geostatic::states(&mesh, &ground)?)?
    );
    let mut bad = mesh.clone();
    bad.crs = "CHANGED".into();
    assert!(geostatic::states(&bad, &ground).is_err());
    if let Seed::IntegrationPoints { points, .. } =
        &mut ground.initialization.geostatic.as_mut().unwrap().seed
    {
        points[0].position_m[0] += 0.01;
    }
    assert!(geostatic::states(&mesh, &ground).is_err());
    let (_, mut bad, _) = fixture(false, false)?;
    bad.bodies[0].body = "Wrong".into();
    assert!(geostatic::states(&mesh, &bad).is_err());
    Ok(())
}
#[test]
fn excessive_initial_strain_preserves_seed_and_never_creates_an_equilibrated_frame() -> Result<()> {
    let (mesh, mut ground, case) = fixture(false, false)?;
    ground
        .initialization
        .geostatic
        .as_mut()
        .unwrap()
        .maximum_initial_engineering_strain = 1e-8;
    let run = stages::solve(&mesh, ground, case)?;
    assert!(!run.complete && run.frames.is_empty());
    let g = run.geostatic.unwrap();
    assert!(!g.complete && g.progress == 0.);
    assert!(g.failure_reason.unwrap().contains("strain"));
    assert_eq!(
        serde_json::to_vec(&g.seed)?,
        serde_json::to_vec(&g.last_committed)?
    );
    assert!(
        g.attempts
            .iter()
            .all(|a| !a.accepted && a.committed_state_unchanged_on_rejection)
    );
    Ok(())
}

#[test]
fn saturated_general_column_matches_effective_weight_and_rejects_internal_water_faces() -> Result<()>
{
    let (mesh, mut ground, mut case) = fixture(false, true)?;
    ground.initialization.water_level_m = Some(1.);
    let cfg = ground.initialization.geostatic.as_mut().unwrap();
    cfg.verification_reject_once = false;
    cfg.hydrostatic_face_sets = vec!["top".into()];
    for m in &mut ground.materials {
        if let soil_fem_3d::soil::Model::MohrCoulomb(p) = &mut m.model {
            p.cohesion_kpa = 1000.;
        }
    }
    case.stages.clear();
    let run = stages::solve(&mesh, ground.clone(), case)?;
    assert!(run.complete, "{:?}", run.failure_reason);
    for (p, state) in run
        .integration_points
        .iter()
        .zip(&run.last_committed.material_states)
    {
        let expected =
            (100. - ground.initialization.water_unit_weight_kn_m3) * (1. - p.position_m[2]);
        assert!(
            (state.stress()[2] - expected).abs() < 1e-5,
            "computed {:?}, expected {expected}",
            state.stress()
        );
    }
    let mut bad = mesh;
    let internal = soil_fem_3d::boundary::surface_owners(&bad)
        .into_iter()
        .find(|(_, o)| o.len() == 2)
        .unwrap()
        .0;
    bad.face_sets.insert("internal".into(), vec![internal]);
    ground
        .initialization
        .geostatic
        .as_mut()
        .unwrap()
        .hydrostatic_face_sets = vec!["internal".into()];
    assert!(geostatic::states(&bad, &ground).is_err());
    Ok(())
}

#[test]
fn sloping_exposed_surface_allows_excavation_without_a_horizontal_top_facet() -> Result<()> {
    let (mut mesh, mut ground, mut case) = fixture(false, false)?;
    for p in &mut mesh.nodes {
        p[2] *= 1. - 0.25 * p[0];
    }
    let layout = mesh.integration_layout()?;
    for region in &mut mesh.regions {
        region.volume_m3 = layout
            .iter()
            .filter(|q| mesh.region_ids[q.element_index] == region.id)
            .map(|q| q.weight_m3)
            .sum();
        let nodes: Vec<_> = mesh
            .tetrahedra
            .iter()
            .enumerate()
            .filter(|(i, _)| mesh.region_ids[*i] == region.id)
            .flat_map(|(_, t)| t.iter().map(|&n| mesh.nodes[n]))
            .collect();
        for a in 0..3 {
            region.bounds_m[0][a] = nodes.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min);
            region.bounds_m[1][a] = nodes.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max);
        }
    }
    ground
        .initialization
        .geostatic
        .as_mut()
        .unwrap()
        .verification_reject_once = false;
    for m in &mut ground.materials {
        if let soil_fem_3d::soil::Model::MohrCoulomb(p) = &mut m.model {
            p.cohesion_kpa = 1000.;
        }
    }
    case.stages = vec![soil_fem_3d::stages::Stage::Excavate {
        name: "sloping_excavation".into(),
        bodies: vec!["UpperClay".into()],
        remaining_surface_pressure_kpa: 0.,
        initial_increment: None,
    }];
    let run = stages::solve(&mesh, ground, case)?;
    assert!(run.complete, "{:?}", run.failure_reason);
    assert!(run.last_committed.active_elements.iter().any(|a| !a));
    assert!(
        run.last_committed
            .excavation_release_load_kn
            .iter()
            .all(|x| *x == 0.)
    );
    assert!(run.excavation_audits[0].zero_release_relative_force_residual < 1e-8);
    Ok(())
}

#[test]
fn opt_in_geostatic_aitken_preserves_restart_and_binds_the_case() -> Result<()> {
    let (mesh, ground, mut case) = fixture(false, true)?;
    case.settings.initial_increment = 0.25;
    assert!(!case.settings.geostatic_aitken);
    let disabled = case.clone();
    assert!(
        serde_json::to_value(&disabled)?["settings"]
            .get("geostatic_aitken")
            .is_none()
    );
    case.settings.geostatic_aitken = true;
    let case: StageCase = serde_json::from_slice(&serde_json::to_vec(&case)?)?;
    assert!(case.settings.geostatic_aitken);
    assert_ne!(
        checkpoint::hash_json(&case)?,
        checkpoint::hash_json(&disabled)?
    );
    let full = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(full.complete, "{:?}", full.failure_reason);
    let saved = stages::solve_until(&mesh, ground.clone(), case.clone(), 1)?;
    assert!(!saved.geostatic.as_ref().unwrap().complete);
    let encoded = serde_json::to_vec(&Checkpoint::seal(&mesh, saved)?)?;
    let mismatch: Checkpoint = serde_json::from_slice(&encoded)?;
    assert!(
        mismatch
            .resume(&mesh, ground.clone(), disabled, None)
            .is_err()
    );
    let cp: Checkpoint = serde_json::from_slice(&encoded)?;
    let resumed = cp.resume(&mesh, ground, case, None)?;
    assert!(resumed.complete);
    assert_eq!(
        serde_json::to_vec(&full.last_committed)?,
        serde_json::to_vec(&resumed.last_committed)?
    );
    assert_eq!(
        serde_json::to_vec(&full.frames)?,
        serde_json::to_vec(&resumed.frames)?
    );
    Ok(())
}

#[test]
fn geostatic_aitken_rejects_mcc() -> Result<()> {
    let (mesh, ground, mut case) = fixture(true, false)?;
    case.settings.geostatic_aitken = true;
    let error = stages::solve(&mesh, ground, case).unwrap_err();
    assert!(error.to_string().contains("geostatic_aitken"), "{error}");
    Ok(())
}

#[test]
fn secant_predictor_is_opt_in_and_rejects_unsupported_cases() -> Result<()> {
    let (mesh, ground, mut case) = fixture(true, false)?;
    assert!(!case.settings.geostatic_secant);
    let original = checkpoint::hash_json(&case)?;
    assert!(
        serde_json::to_value(&case)?["settings"]
            .get("geostatic_secant")
            .is_none()
    );
    case.settings.geostatic_secant = true;
    let enabled: StageCase = serde_json::from_slice(&serde_json::to_vec(&case)?)?;
    assert_ne!(checkpoint::hash_json(&enabled)?, original);
    let error = stages::solve(&mesh, ground, enabled).unwrap_err();
    assert!(error.to_string().contains("geostatic_secant"), "{error}");
    Ok(())
}

#[test]
fn retaining_a_geostatic_iterate_is_opt_in_and_bound_to_the_checkpoint() -> Result<()> {
    let (mesh, ground, mut case) = fixture(false, false)?;
    case.settings.geostatic_secant = true;
    case.settings.material_maximum_substep = 1e-5;
    assert!(!case.settings.geostatic_retain_iterate);
    assert!(
        serde_json::to_value(&case)?["settings"]
            .get("geostatic_retain_iterate")
            .is_none()
    );
    let disabled = case.clone();
    case.settings.geostatic_retain_iterate = true;
    let enabled: StageCase = serde_json::from_slice(&serde_json::to_vec(&case)?)?;
    assert_ne!(
        checkpoint::hash_json(&enabled)?,
        checkpoint::hash_json(&disabled)?
    );
    let full = stages::solve(&mesh, ground.clone(), enabled.clone())?;
    assert!(full.complete, "{:?}", full.failure_reason);
    let geo = full.geostatic.as_ref().unwrap();
    assert!(geo.attempts.iter().any(|a| !a.accepted));
    assert!(
        geo.attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    let partial = stages::solve_until(&mesh, ground.clone(), enabled.clone(), 1)?;
    let raw = serde_json::to_vec(&Checkpoint::seal(&mesh, partial)?)?;
    let wrong: Checkpoint = serde_json::from_slice(&raw)?;
    assert!(wrong.resume(&mesh, ground.clone(), disabled, None).is_err());
    let saved: Checkpoint = serde_json::from_slice(&raw)?;
    let resumed = saved.resume(&mesh, ground, enabled, None)?;
    assert_eq!(
        serde_json::to_vec(&resumed.frames)?,
        serde_json::to_vec(&full.frames)?
    );
    let (mesh, ground, mut mcc) = fixture(true, false)?;
    mcc.settings.geostatic_retain_iterate = true;
    let err = stages::solve(&mesh, ground, mcc).unwrap_err();
    assert!(
        err.to_string().contains("geostatic_retain_iterate"),
        "{err}"
    );
    Ok(())
}

#[test]
fn retention_reuses_only_the_last_evaluated_displacement() -> Result<()> {
    use soil_fem_3d::stage_control::{Kind, Observer, Progress};
    use std::cell::{Cell, RefCell};
    #[derive(Default)]
    struct Check {
        last: RefCell<serde_json::Value>,
        pending: Cell<bool>,
        retained: Cell<usize>,
    }
    impl Observer for Check {
        fn diagnostic_enabled(&self, stage: usize, _: f64) -> bool {
            stage == 0
        }

        fn on_diagnostic(&self, data: &serde_json::Value) -> Result<()> {
            match data["kind"].as_str() {
                Some("iterate") => {
                    if self.pending.get() {
                        assert_eq!(*self.last.borrow(), data["displacement_m"]);
                    }
                    self.last.replace(data["displacement_m"].clone());
                }
                Some("repartition") => {
                    assert_ne!(*self.last.borrow(), data["displacement_m"]);
                    self.pending.set(true);
                }
                _ => {}
            }
            Ok(())
        }

        fn on_progress(&self, event: &Progress) -> Result<()> {
            if event.kind == Kind::Newton {
                let retained = event.reason.as_deref() == Some("material_repartition_retain");
                assert_eq!(retained, self.pending.replace(false));
                if retained {
                    assert_eq!(event.stage_index, 0);
                    self.retained.set(self.retained.get() + 1);
                }
            }
            Ok(())
        }
    }
    let (mesh, ground, mut case) = fixture(false, false)?;
    case.settings.geostatic_retain_iterate = true;
    case.settings.material_maximum_substep = 1e-5;
    let check = Check::default();
    let run = stages::solve_observed(&mesh, ground, case, &check)?;
    assert!(run.complete, "{:?}", run.failure_reason);
    assert!(check.retained.get() > 0 && !check.pending.get());
    Ok(())
}

#[test]
fn recheck_uses_only_a_verified_displacement_and_preserves_resume() -> Result<()> {
    use soil_fem_3d::stage_control::{Kind, Observer, Progress};
    use std::cell::{Cell, RefCell};

    #[derive(Default)]
    struct Check {
        prior: RefCell<serde_json::Value>,
        proposal: RefCell<serde_json::Value>,
        decision: Cell<Option<(bool, f64)>>,
        taken: Cell<usize>,
    }
    impl Observer for Check {
        fn diagnostic_enabled(&self, stage: usize, _: f64) -> bool {
            stage == 0
        }
        fn on_diagnostic(&self, data: &serde_json::Value) -> Result<()> {
            match data["kind"].as_str() {
                Some("iterate") => {
                    if let Some((take, force)) = self.decision.get() {
                        let expected = if take { &self.proposal } else { &self.prior };
                        assert_eq!(data["displacement_m"], *expected.borrow());
                        assert_eq!(data["relative_force_residual"].as_f64(), Some(force));
                    }
                    self.prior.replace(data["displacement_m"].clone());
                }
                Some("repartition") => {
                    self.proposal.replace(data["displacement_m"].clone());
                }
                Some("repartition_check") => {
                    let alpha = data["alpha"].as_f64().unwrap();
                    let old = data["before"].as_f64().unwrap();
                    let current = data["refreshed"].as_f64().unwrap();
                    let trial = data["trial"].as_f64();
                    let take = trial.is_some_and(|r| r < old.min(current) * (1. - 1e-4 * alpha));
                    assert_eq!(data["take"], take);
                    let force = if take { trial.unwrap() } else { current };
                    assert!(self.decision.replace(Some((take, force))).is_none());
                }
                _ => {}
            }
            Ok(())
        }
        fn on_progress(&self, event: &Progress) -> Result<()> {
            if event.kind == Kind::Newton {
                let step = event.reason.as_deref() == Some("material_repartition_step");
                assert_eq!(step, self.decision.take().is_some_and(|(take, _)| take));
                if step {
                    assert_eq!(event.stage_index, 0);
                    self.taken.set(self.taken.get() + 1);
                }
            }
            Ok(())
        }
    }
    let (mesh, ground, mut case) = fixture(false, false)?;
    assert!(
        serde_json::to_value(&case)?["settings"]
            .get("geostatic_recheck_step")
            .is_none()
    );
    case.settings.geostatic_secant = true;
    case.settings.material_maximum_substep = 1e-5;
    case.settings.geostatic_retain_iterate = true;
    let disabled = case.clone();
    case.settings.geostatic_recheck_step = true;
    for (retain, aitken) in [(false, false), (true, true)] {
        let mut invalid = case.clone();
        invalid.settings.geostatic_retain_iterate = retain;
        invalid.settings.geostatic_aitken = aitken;
        let err = stages::solve(&mesh, ground.clone(), invalid).unwrap_err();
        assert!(err.to_string().contains("geostatic_recheck_step"), "{err}");
    }
    let check = Check::default();
    let full = stages::solve_observed(&mesh, ground.clone(), case.clone(), &check)?;
    assert!(full.complete, "{:?}", full.failure_reason);
    assert!(check.taken.get() > 0 && check.decision.get().is_none());
    assert!(
        full.geostatic
            .as_ref()
            .unwrap()
            .attempts
            .iter()
            .all(|a| a.accepted || a.committed_state_unchanged_on_rejection)
    );
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), 1)?;
    let raw = serde_json::to_vec(&Checkpoint::seal(&mesh, partial)?)?;
    let wrong: Checkpoint = serde_json::from_slice(&raw)?;
    assert!(wrong.resume(&mesh, ground.clone(), disabled, None).is_err());
    let saved: Checkpoint = serde_json::from_slice(&raw)?;
    let resumed = saved.resume(&mesh, ground, case, None)?;
    assert_eq!(
        serde_json::to_vec(&resumed.frames)?,
        serde_json::to_vec(&full.frames)?
    );
    Ok(())
}

#[test]
fn accepted_secant_seed_respects_material_substep() -> Result<()> {
    use soil_fem_3d::stage_control::{Kind, Observer, Progress};
    use std::cell::{Cell, RefCell};

    #[derive(Default)]
    struct Column {
        partitions: Cell<usize>,
        growth: Cell<Option<usize>>,
        restarts: Cell<usize>,
        accepted: RefCell<Vec<(f64, usize)>>,
    }

    impl Observer for Column {
        fn diagnostic_enabled(&self, stage: usize, _: f64) -> bool {
            stage == 0
        }

        fn on_diagnostic(&self, value: &serde_json::Value) -> Result<()> {
            if value["kind"] == "repartition" {
                let iteration = value["iteration"].as_u64().unwrap() as usize;
                assert_eq!(self.growth.replace(Some(iteration + 1)), None);
            }
            Ok(())
        }

        fn on_progress(&self, event: &Progress) -> Result<()> {
            if event.stage_index == 0 && event.kind == Kind::Newton {
                if let Some(next) = self.growth.take() {
                    assert_eq!(event.newton_iteration, Some(next));
                    assert_eq!(event.reason.as_deref(), Some("material_repartition_reset"));
                    self.restarts.set(self.restarts.get() + 1);
                } else {
                    assert!(event.reason.is_none());
                }
                self.partitions
                    .set(event.maximum_material_partitions.unwrap());
            }
            Ok(())
        }

        fn on_accepted_displacement(
            &self,
            stage: usize,
            _progress: f64,
            u: &[[f64; 3]],
        ) -> Result<()> {
            assert_eq!(stage, 0);
            self.accepted
                .borrow_mut()
                .push((u[8][2], self.partitions.get()));
            Ok(())
        }

        fn stop_requested(&self) -> Result<bool> {
            Ok(self.accepted.borrow().len() == 2)
        }
    }

    let (mesh, ground, mut case) = fixture(false, false)?;
    case.settings.initial_increment = 0.125;
    case.settings.geostatic_secant = true;
    let limit = 1e-5;
    case.settings.material_maximum_substep = limit;
    let column = Column::default();
    let run = stages::solve_observed(&mesh, ground, case, &column)?;
    let record = run.geostatic.unwrap();
    assert!(column.restarts.get() > 0);
    assert!(column.growth.get().is_none());
    let steps = column.accepted.into_inner();
    assert_eq!(steps.len(), 2);
    let last = record.attempts.last().unwrap();
    assert!(last.accepted && last.newton_iterations == Some(0));
    // Along the vertical line from fixed node 0 to node 8, the largest
    // element strain bounds the change in the column's average strain.
    let height = mesh.nodes[8][2] - mesh.nodes[0][2];
    let strain = (steps[1].0 - steps[0].0).abs() / height;
    assert!(strain > limit);
    assert!(steps[1].1 as f64 * limit >= strain, "{steps:?}");
    Ok(())
}

#[test]
fn secant_prediction_survives_cutback_and_multiple_checkpoints() -> Result<()> {
    let (mesh, ground, mut case) = fixture(false, true)?;
    case.settings.initial_increment = 0.3;
    let disabled = case.clone();
    let ordinary = stages::solve(&mesh, ground.clone(), disabled.clone())?;
    let reference = ordinary.geostatic.as_ref().unwrap();
    assert!(reference.complete && reference.secant_previous.is_none());
    assert!(
        serde_json::to_value(reference)?
            .get("secant_previous")
            .is_none()
    );
    case.settings.geostatic_secant = true;
    for relaxation in [false, true] {
        case.settings.geostatic_aitken = relaxation;
        let full = stages::solve(&mesh, ground.clone(), case.clone())?;
        assert!(full.complete, "{:?}", full.failure_reason);
        let g = full.geostatic.as_ref().unwrap();
        assert!(g.complete && g.secant_previous.is_none());
        assert!(g.verification_rejection_done);
        assert!(!g.attempts[0].accepted);
        assert!(g.attempts[0].committed_state_unchanged_on_rejection);
        assert_eq!(g.attempts[1].progress_to, 0.15);
        // The shortened final step must use the actual interval, not 0.15.
        assert!(g.attempts.last().unwrap().progress_from > 0.85);
        if !relaxation {
            let iterations = |r: &geostatic::Report| {
                r.attempts
                    .iter()
                    .map(|a| a.newton_iterations)
                    .collect::<Vec<_>>()
            };
            assert_ne!(iterations(g), iterations(reference));
        }
        let saved = stages::solve_until(&mesh, ground.clone(), case.clone(), 1)?;
        let first = saved.geostatic.as_ref().unwrap();
        let prev = first.secant_previous.as_ref().unwrap();
        assert_eq!(prev.progress, 0.);
        assert_eq!(prev.displacement_m, first.seed.displacement_m);
        let u = first.last_committed.displacement_m.clone();
        let raw = serde_json::to_vec(&Checkpoint::seal(&mesh, saved)?)?;
        let wrong: Checkpoint = serde_json::from_slice(&raw)?;
        assert!(
            wrong
                .resume(&mesh, ground.clone(), disabled.clone(), None)
                .is_err()
        );
        let cp: Checkpoint = serde_json::from_slice(&raw)?;
        let second = cp.resume(&mesh, ground.clone(), case.clone(), Some(1))?;
        let previous = second
            .geostatic
            .as_ref()
            .unwrap()
            .secant_previous
            .as_ref()
            .unwrap();
        assert_eq!(previous.progress, 0.15);
        assert_eq!(previous.displacement_m, u);
        let raw = serde_json::to_vec(&Checkpoint::seal(&mesh, second)?)?;
        let cp: Checkpoint = serde_json::from_slice(&raw)?;
        let resumed = cp.resume(&mesh, ground.clone(), case.clone(), None)?;
        assert!(resumed.complete);
        assert_eq!(
            serde_json::to_vec(&resumed.last_committed)?,
            serde_json::to_vec(&full.last_committed)?
        );
        assert_eq!(
            serde_json::to_vec(&resumed.frames)?,
            serde_json::to_vec(&full.frames)?
        );
        let other = resumed.geostatic.as_ref().unwrap();
        assert_eq!(g.attempts.len(), other.attempts.len());
        for (a, b) in g.attempts.iter().zip(&other.attempts) {
            assert_eq!(a.newton_iterations, b.newton_iterations);
            assert_eq!(a.relative_force_residual, b.relative_force_residual);
            assert_eq!(a.accepted, b.accepted);
        }
    }
    Ok(())
}

#[test]
fn secant_rejects_malformed_checkpoint_even_with_new_checksum() -> Result<()> {
    let (mesh, ground, mut case) = fixture(false, false)?;
    case.settings.geostatic_secant = true;
    case.settings.initial_increment = 0.25;
    let saved = stages::solve_until(&mesh, ground.clone(), case.clone(), 1)?;
    let raw = serde_json::to_vec(&Checkpoint::seal(&mesh, saved)?)?;
    for kind in 0..4 {
        let mut cp: Checkpoint = serde_json::from_slice(&raw)?;
        let prev = &mut cp.run.geostatic.as_mut().unwrap().secant_previous;
        match kind {
            0 => *prev = None,
            1 => prev.as_mut().unwrap().progress = 0.125,
            2 => prev.as_mut().unwrap().displacement_m.clear(),
            _ => prev.as_mut().unwrap().displacement_m[0][2] += 0.1,
        }
        cp.run_sha256 = checkpoint::hash_json(&cp.run)?;
        let err = cp
            .resume(&mesh, ground.clone(), case.clone(), None)
            .unwrap_err();
        assert!(err.to_string().contains("geostatic_secant"), "{err}");
    }
    Ok(())
}
