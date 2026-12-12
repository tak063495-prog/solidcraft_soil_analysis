use soil_fem_3d::{
    Result,
    checkpoint::{Checkpoint, hash_json},
    ground::Ground,
    joint_law::Status,
    mesh::Mesh,
    stages::{self, Stage, StageCase},
};

fn setup(enabled: bool) -> Result<StageCase> {
    let mut case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-water-cycle.json"))?;
    case.settings.initial_increment = 1. / 16.;
    case.settings.minimum_increment = 1. / (16. * 65536.);
    case.verification_reject_once_stages.clear();
    let joints = case.joint_system.as_mut().unwrap();
    joints.maximum_increment_m = 5e-5;
    joints.global_step_control = Some(serde_json::from_value(serde_json::json!({"path_error":{
        "slip_scale_m":1e-4, "dissipation_scale_kpa_m":1e-2, "minimum_contact_substeps":4,
        "event_proposal":true, "reequilibrate_endpoints":true, "semismooth_contact":true,
        "localize_friction_events":true, "resolve_slip_path":true, "predict_reclosure":enabled
    }}))?);
    for stage in &mut case.stages {
        if let Stage::Boundary {
            initial_increment, ..
        } = stage
        {
            *initial_increment = Some(case.settings.initial_increment);
        }
    }
    case.validate()?;
    Ok(case)
}

#[test]
fn reclosure_is_explicit_and_requires_a_resolved_friction_path() -> Result<()> {
    let off = setup(false)?;
    let mut on = setup(true)?;
    let mut legacy = serde_json::to_value(&on)?;
    let path = legacy["joint_system"]["global_step_control"]["path_error"]
        .as_object_mut()
        .unwrap();
    assert_eq!(path.remove("predict_reclosure").unwrap(), true);
    assert_eq!(serde_json::to_value(&off)?, legacy);
    assert_ne!(hash_json(&off)?, hash_json(&on)?);
    let path = on
        .joint_system
        .as_mut()
        .unwrap()
        .global_step_control
        .as_mut()
        .unwrap()
        .path_error
        .as_mut()
        .unwrap();
    path.resolve_slip_path = false;
    assert!(
        on.validate()
            .unwrap_err()
            .to_string()
            .contains("predict_reclosure")
    );
    Ok(())
}

fn strip_clock(value: &mut serde_json::Value) {
    match value {
        serde_json::Value::Object(m) => {
            m.remove("elapsed_seconds");
            m.values_mut().for_each(strip_clock);
        }
        serde_json::Value::Array(a) => a.iter_mut().for_each(strip_clock),
        _ => {}
    }
}

#[test]
fn reclosure_retries_rollback_and_replay_through_a_checkpoint() -> Result<()> {
    let mesh: Mesh = serde_json::from_str(include_str!(
        "../examples/joint-water-column-tet10-mesh.json"
    ))?;
    let ground: Ground =
        serde_json::from_str(include_str!("../examples/ground-joint-water-mc.json"))?;
    let case = setup(true)?;
    let whole = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(whole.complete, "{:?}", whole.failure_reason);
    let mut rejected_closings = 0;
    let mut accepted_closings = 0;
    let mut before_close = None;
    let mut accepted = 0;
    for attempt in whole
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .chain(&whole.attempts)
    {
        let e = attempt.joint_path_error.as_ref().unwrap();
        let closes = |i: usize| {
            (e.old_status[i] == Status::Open && e.midpoint_status[i] != Status::Open)
                || (e.midpoint_status[i] == Status::Open && e.fine_status[i] != Status::Open)
        };
        if attempt.accepted {
            accepted += 1;
            accepted_closings += (0..e.fine_status.len()).filter(|&i| closes(i)).count();
            assert!(!e.reject);
            assert!(e.maximum_slip_error_m <= e.slip_budget_m);
            assert!(e.maximum_dissipation_error_kpa_m <= e.dissipation_budget_kpa_m);
            for r in [
                attempt.relative_force_residual.unwrap(),
                e.midpoint_relative_force_residual,
                e.fine_relative_force_residual,
            ] {
                assert!(r <= 1e-10);
            }
        } else {
            assert!(e.reject && attempt.committed_state_unchanged_on_rejection);
            if let Some((t, i)) = e.friction_event_target
                && closes(i)
            {
                assert!(attempt.progress_from < t && t < attempt.progress_to);
                assert!(e.proposed_increment.unwrap() < e.actual_increment);
                rejected_closings += 1;
                before_close.get_or_insert(accepted);
            }
        }
    }
    assert!(accepted_closings > 0 && rejected_closings > 0);
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), before_close.unwrap())?;
    assert!(!partial.complete);
    let checkpoint = Checkpoint::seal(&mesh, partial)?;
    let bytes = serde_json::to_vec(&checkpoint)?;
    let invalid: Checkpoint = serde_json::from_slice(&bytes)?;
    assert!(
        invalid
            .resume(&mesh, ground.clone(), setup(false)?, None)
            .is_err()
    );
    let checkpoint: Checkpoint = serde_json::from_slice(&bytes)?;
    let resumed = checkpoint.resume(&mesh, ground, case, None)?;
    let mut a = serde_json::to_value(whole)?;
    let mut b = serde_json::to_value(resumed)?;
    strip_clock(&mut a);
    strip_clock(&mut b);
    assert_eq!(a, b);
    Ok(())
}
