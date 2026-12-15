use serde_json::{Value, json};
use soil_fem_3d::{
    Result,
    checkpoint::Checkpoint,
    ground::Ground,
    mesh::Mesh,
    stages::{self, StageCase},
};

fn sample() -> Result<Value> {
    let mut case: Value =
        serde_json::from_str(include_str!("../examples/stages-joint-water-cycle.json"))?;
    case["stages"] = json!([
        {"kind":"boundary","name":"first","target_factor":0.002},
        {"kind":"boundary","name":"second","target_factor":0.001}
    ]);
    case["verification_reject_once_stages"] = json!(["first"]);
    case["settings"]["mc_seed_void_ratio"] = json!(true);
    case["settings"]["boundary_refinements"] = json!({
        "first":{"minimum_contact_substeps":8,"minimum_increment":0.00048828125}
    });
    case["joint_system"]["global_step_control"] = json!({"path_error":{
        "event_proposal":true,"localize_friction_events":true,"resolve_slip_path":true,
        "one_sided_reclosure":true,"semismooth_contact":true,"reequilibrate_endpoints":true,
        "slip_scale_m":0.0001,"dissipation_scale_kpa_m":0.01,"minimum_contact_substeps":4
    }});
    Ok(case)
}

fn inputs() -> Result<(Mesh, Ground, StageCase)> {
    Ok((
        serde_json::from_str(include_str!(
            "../examples/joint-water-column-tet10-mesh.json"
        ))?,
        serde_json::from_str(include_str!("../examples/ground-joint-water-mc.json"))?,
        serde_json::from_value(sample()?)?,
    ))
}

#[test]
fn settings_are_opt_in_and_reject_unusable_refinements() -> Result<()> {
    let mut value = sample()?;
    let legacy: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-water-cycle.json"))?;
    let serialized = serde_json::to_value(legacy)?;
    assert!(serialized["settings"].get("mc_seed_void_ratio").is_none());
    assert!(serialized["settings"].get("boundary_refinements").is_none());
    serde_json::from_value::<StageCase>(value.clone())?.validate()?;
    let mut weighted = value.clone();
    weighted["settings"]["boundary_refinements"] = json!({"first":{"weight_closed_slip":true}});
    serde_json::from_value::<StageCase>(weighted.clone())?.validate()?;
    let path = &mut weighted["joint_system"]["global_step_control"]["path_error"];
    path["resolve_slip_path"] = json!(false);
    path["one_sided_reclosure"] = json!(false);
    assert!(
        serde_json::from_value::<StageCase>(weighted)?
            .validate()
            .is_err()
    );
    for bad in [
        json!({"missing":{"minimum_contact_substeps":32}}),
        json!({"first":{}}),
        json!({"first":{"weight_closed_slip":false}}),
        json!({"first":{"cap_closed_increment":false}}),
        json!({"first":{"cap_sliding_increment":false}}),
        json!({"first":{"cap_closed_increment":true,"cap_sliding_increment":true}}),
        json!({"first":{"minimum_contact_substeps":3}}),
        json!({"first":{"minimum_contact_substeps":50001}}),
        json!({"second":{"minimum_increment":0.0}}),
        json!({"second":{"minimum_increment":0.01}}),
    ] {
        value["settings"]["boundary_refinements"] = bad;
        assert!(
            serde_json::from_value::<StageCase>(value.clone())?
                .validate()
                .is_err()
        );
    }
    let mut value = sample()?;
    value["joint_system"]["global_step_control"]["path_error"]["resolve_slip_path"] = json!(false);
    assert!(
        serde_json::from_value::<StageCase>(value.clone())?
            .validate()
            .is_err()
    );
    value["joint_system"]["global_step_control"] = Value::Null;
    assert!(
        serde_json::from_value::<StageCase>(value)?
            .validate()
            .is_err()
    );
    Ok(())
}

#[test]
fn closed_cap_is_optional_and_requires_the_retained_path() -> Result<()> {
    let mut value = sample()?;
    let previous: StageCase = serde_json::from_value(value.clone())?;
    value["settings"]["boundary_refinements"]["first"]["cap_closed_increment"] = json!(false);
    let disabled: StageCase = serde_json::from_value(value.clone())?;
    assert_eq!(
        serde_json::to_vec(&previous)?,
        serde_json::to_vec(&disabled)?
    );
    value["settings"]["boundary_refinements"] = json!({"first":{"cap_closed_increment":true}});
    serde_json::from_value::<StageCase>(value.clone())?.validate()?;
    let path = &mut value["joint_system"]["global_step_control"]["path_error"];
    path["one_sided_reclosure"] = json!(false);
    path["resolve_slip_path"] = json!(false);
    assert!(
        serde_json::from_value::<StageCase>(value)?
            .validate()
            .is_err()
    );
    Ok(())
}

#[test]
fn sliding_cap_is_optional_and_requires_a_resolved_path() -> Result<()> {
    let mut value = sample()?;
    let previous: StageCase = serde_json::from_value(value.clone())?;
    value["settings"]["boundary_refinements"]["first"]["cap_sliding_increment"] = json!(false);
    let disabled: StageCase = serde_json::from_value(value.clone())?;
    assert_eq!(
        serde_json::to_vec(&previous)?,
        serde_json::to_vec(&disabled)?
    );
    value["settings"]["boundary_refinements"] = json!({"first":{"cap_sliding_increment":true}});
    serde_json::from_value::<StageCase>(value.clone())?.validate()?;
    let path = &mut value["joint_system"]["global_step_control"]["path_error"];
    path["one_sided_reclosure"] = json!(false);
    path["resolve_slip_path"] = json!(false);
    assert!(
        serde_json::from_value::<StageCase>(value)?
            .validate()
            .is_err()
    );
    Ok(())
}

#[test]
fn sliding_cap_follows_the_retained_path_and_survives_a_restart() -> Result<()> {
    use soil_fem_3d::joint_law::Status;
    let (mesh, ground, _) = inputs()?;
    let mut value: Value =
        serde_json::from_str(include_str!("../examples/stages-joint-water-refined.json"))?;
    value["stages"].as_array_mut().unwrap().truncate(1);
    value["settings"]["boundary_refinements"] = json!({"shear":{"cap_sliding_increment":true}});
    let case: StageCase = serde_json::from_value(value)?;
    let full = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(full.complete, "{:?}", full.failure_reason);
    let mut stuck = false;
    let mut capped = None;
    for (i, a) in full.attempts.iter().enumerate() {
        if !a.accepted || a.progress_to == 1. {
            continue;
        }
        let path = a.joint_path_error.as_ref().unwrap();
        let states = [&path.old_status, &path.midpoint_status, &path.fine_status];
        let limit = path.base_increment * 0.5;
        if states
            .iter()
            .all(|s| !s.is_empty() && s.iter().all(|p| matches!(p, Status::Slip)))
        {
            let next = path.proposed_increment.unwrap();
            assert!(next <= limit);
            if next == limit {
                capped = Some(i);
            }
        } else if path.proposed_increment == Some(path.base_increment) {
            stuck = true;
        }
    }
    assert!(stuck);
    let cut = capped.expect("no capped slip step") + 1;
    let geo = full
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .filter(|a| a.accepted)
        .count();
    let partial = stages::solve_until(
        &mesh,
        ground.clone(),
        case.clone(),
        geo + full.attempts[..cut].iter().filter(|a| a.accepted).count(),
    )?;
    assert_eq!(partial.attempts.len(), cut);
    let checkpoint = Checkpoint::seal(&mesh, partial)?;
    let mut other = case.clone();
    other.settings.boundary_refinements.clear();
    assert!(checkpoint.verify(&mesh, &ground, &other).is_err());
    let resumed = checkpoint.resume(&mesh, ground, case, None)?;
    assert!(resumed.complete);
    assert_eq!(
        resumed.attempts[cut].progress_to,
        full.attempts[cut].progress_to
    );
    assert_eq!(
        serde_json::to_value(&resumed.last_committed)?,
        serde_json::to_value(&full.last_committed)?
    );
    Ok(())
}

#[test]
fn closed_cap_reduces_only_the_next_proposal_and_survives_restart() -> Result<()> {
    fn without_timings(value: &mut Value) {
        match value {
            Value::Object(m) => {
                m.remove("elapsed_seconds");
                m.values_mut().for_each(without_timings);
            }
            Value::Array(items) => items.iter_mut().for_each(without_timings),
            _ => (),
        }
    }
    let (mesh, ground, mut case) = inputs()?;
    // Start with a full first step so the next anchor cannot itself force a half step.
    case.verification_reject_once_stages.clear();
    let baseline = case.clone();
    case.settings
        .boundary_refinements
        .get_mut("first")
        .unwrap()
        .cap_closed_increment = true;
    let reference = stages::solve(&mesh, ground.clone(), baseline.clone())?;
    let geo = reference
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .filter(|a| a.accepted)
        .count();
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), geo + 1)?;
    let first = partial.attempts.last().unwrap();
    assert_eq!(first.stage, "first");
    assert!(first.accepted);
    assert_eq!(first.progress_to, 0.25);
    let mut expected = serde_json::to_value(&reference.attempts[0])?;
    assert_eq!(
        expected["joint_path_error"]["proposed_increment"],
        json!(0.25)
    );
    expected["joint_path_error"]["proposed_increment"] = json!(0.125);
    let mut actual = serde_json::to_value(first)?;
    without_timings(&mut expected);
    without_timings(&mut actual);
    assert_eq!(actual, expected);
    let checkpoint = Checkpoint::seal(&mesh, partial)?;
    assert!(checkpoint.verify(&mesh, &ground, &baseline).is_err());
    let whole = stages::solve(&mesh, ground.clone(), case.clone())?;
    let resumed = checkpoint.resume(&mesh, ground, case, None)?;
    assert!(resumed.complete);
    assert_eq!(resumed.attempts[1].progress_to, 0.375);
    let ends = |run: &stages::Run, name: &str| {
        run.attempts
            .iter()
            .filter(|a| a.stage == name && a.accepted)
            .map(|a| a.progress_to)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        ends(&resumed, "first"),
        vec![0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.]
    );
    assert_eq!(ends(&resumed, "second"), ends(&reference, "second"));
    let mut planned = serde_json::to_value(&whole.attempts)?;
    let mut restarted = serde_json::to_value(&resumed.attempts)?;
    without_timings(&mut planned);
    without_timings(&mut restarted);
    assert_eq!(restarted, planned);
    assert_eq!(
        serde_json::to_value(&whole.frames)?,
        serde_json::to_value(&resumed.frames)?
    );
    Ok(())
}

#[test]
fn reference_volume_rejects_nonzero_initial_factor() -> Result<()> {
    let (mesh, mut ground, case) = inputs()?;
    ground
        .initialization
        .geostatic
        .as_mut()
        .unwrap()
        .initial_boundary_factor = 0.001;
    let err = stages::solve(&mesh, ground, case).unwrap_err();
    assert!(err.to_string().contains("mc_seed_void_ratio"), "{err}");
    Ok(())
}

#[test]
fn boundary_refinement_survives_rejection_checkpoint_and_resume() -> Result<()> {
    let (mesh, ground, mut case) = inputs()?;
    let unweighted = case.clone();
    case.settings
        .boundary_refinements
        .get_mut("first")
        .unwrap()
        .weight_closed_slip = true;
    let run = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(run.complete, "{:?}", run.failure_reason);
    assert!(
        run.attempts
            .iter()
            .any(|a| a.stage == "first" && !a.accepted && a.committed_state_unchanged_on_rejection)
    );
    let geo = run
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .filter(|a| a.accepted)
        .count();
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), geo + 1)?;
    let checkpoint = Checkpoint::seal(&mesh, partial)?;
    assert!(checkpoint.verify(&mesh, &ground, &unweighted).is_err());
    let mut other = case.clone();
    other.settings.boundary_refinements.clear();
    assert!(checkpoint.verify(&mesh, &ground, &other).is_err());
    let resumed = checkpoint.resume(&mesh, ground, case, None)?;
    assert!(resumed.complete);
    assert_eq!(
        serde_json::to_value(&run.frames)?,
        serde_json::to_value(&resumed.frames)?
    );
    assert_eq!(
        serde_json::to_value(&run.last_committed)?,
        serde_json::to_value(&resumed.last_committed)?
    );
    Ok(())
}

#[test]
fn closed_slip_proposal_is_saved_and_used_after_restarting() -> Result<()> {
    check_weighted_restart(false)
}

#[test]
fn cap_preserves_a_smaller_slip_proposal_on_recontact() -> Result<()> {
    check_weighted_restart(true)
}

fn check_weighted_restart(cap: bool) -> Result<()> {
    let (mesh, ground, _) = inputs()?;
    let mut case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-water-refined.json"))?;
    case.stages.truncate(3);
    case.settings.boundary_refinements.remove("reload");
    // Without weighting, the last 1/16 interval is split into four pieces.
    let original = case.clone();
    case.settings
        .boundary_refinements
        .get_mut("recontact")
        .unwrap()
        .cap_closed_increment = cap;
    case.settings
        .boundary_refinements
        .get_mut("recontact")
        .unwrap()
        .weight_closed_slip = true;
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), 239)?;
    // A resolved open path must still permit a full step. The cap acts only
    // on a later proposal whose retained path is closed at all three states.
    assert!(partial.attempts.iter().any(|a| {
        a.stage == "recontact"
            && a.accepted
            && a.joint_path_error.as_ref().is_some_and(|audit| {
                audit
                    .fine_status
                    .iter()
                    .all(|s| matches!(s, soil_fem_3d::joint_law::Status::Open))
                    && !audit.fine_status.is_empty()
                    && audit.proposed_increment == Some(audit.base_increment)
            })
    }));
    let last = partial.attempts.last().unwrap();
    assert_eq!(last.stage, "recontact");
    assert!(last.accepted);
    assert_eq!(last.progress_to, 15. / 16.);
    let path = last.joint_path_error.as_ref().unwrap();
    assert_eq!(path.proposed_increment, Some(1. / 80.));
    assert_eq!(path.slip_budget_m, 1e-4 / 256.);
    assert_eq!(path.dissipation_budget_kpa_m, 0.01 / 256.);
    let count = partial.attempts.len();
    let checkpoint = Checkpoint::seal(&mesh, partial)?;
    assert!(checkpoint.verify(&mesh, &ground, &original).is_err());
    let resumed = checkpoint.resume(&mesh, ground, case, None)?;
    assert!(resumed.complete, "{:?}", resumed.failure_reason);
    assert_eq!(resumed.attempts[count].progress_to, 0.95);
    assert_eq!(resumed.attempts.last().unwrap().progress_to, 1.);
    Ok(())
}
