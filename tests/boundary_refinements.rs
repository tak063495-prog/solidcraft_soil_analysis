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
    for bad in [
        json!({"missing":{"minimum_contact_substeps":32}}),
        json!({"first":{}}),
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
    let (mesh, ground, case) = inputs()?;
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
