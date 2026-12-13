use soil_fem_3d::{
    Error, Result,
    mcc::{Integration, Parameters, State},
};

fn failed_request() -> Result<(Parameters, State, [f64; 6])> {
    let mut value: serde_json::Value =
        serde_json::from_str(include_str!("../examples/mcc-midpoint-study.jsonl"))?;
    assert_eq!(value["id"], "p9/4/461/1/-3530/1");
    Ok((
        serde_json::from_value(value["law"].take())?,
        serde_json::from_value(value["state"].take())?,
        serde_json::from_value(value["strain"].take())?,
    ))
}

#[test]
fn retry_keeps_the_failure_and_compares_two_new_successes() -> Result<()> {
    let (law, state, strain) = failed_request()?;
    let parent = serde_json::to_vec(&state)?;
    let original = law
        .implicit_stress_tangent_partition(&state, strain, 1)
        .unwrap_err();
    assert!(matches!(original, Error::Material(_)));
    let study = law.midpoint_partition_study(&state, strain, 1, 64, 1e-3)?;
    assert_eq!(
        study
            .attempts
            .iter()
            .map(|a| a.substeps)
            .collect::<Vec<_>>(),
        [1, 2, 4, 8, 16, 32]
    );
    assert_eq!(study.attempts[0].error, Some(original.to_string()));
    assert!(study.attempts[0].change.is_none());
    assert!(study.attempts[1].error.is_none());
    assert!(study.attempts[1].change.is_none());
    let last = study.attempts.last().unwrap().change.as_ref().unwrap();
    assert!((last.tangent - 0.00041928369378439094).abs() < 1e-12);
    assert!(last.stress <= 1e-3 && last.pressure <= 1e-3 && last.tangent <= 1e-3);
    let (selected, tangent) = study.selected.unwrap();
    let (fixed, reference) = law.implicit_stress_tangent_partition(&state, strain, 32)?;
    assert_eq!(serde_json::to_vec(&selected)?, serde_json::to_vec(&fixed)?);
    assert_eq!(tangent, reference);
    assert_eq!(parent, serde_json::to_vec(&state)?);
    Ok(())
}

#[test]
fn exhausted_budget_returns_no_provisional_state() -> Result<()> {
    let (law, state, strain) = failed_request()?;
    for factor in [2, 4, 8, 16] {
        let study = law.midpoint_partition_study(&state, strain, 1, factor, 1e-3)?;
        assert_eq!(study.attempts.last().unwrap().substeps, factor);
        assert!(study.selected.is_none());
    }
    let early = law.midpoint_partition_study(&state, strain, 1, 4, 1.)?;
    assert_eq!(early.selected.unwrap().0.substeps, 4);
    Ok(())
}

#[test]
fn reject_invalid_parameters_before_any_retry() -> Result<()> {
    let (mut law, mut state, strain) = failed_request()?;
    for (count, factor, tolerance) in [
        (0, 2, 0.1),
        (1, 1, 0.1),
        (1, 3, 0.1),
        (1, 4, f64::NAN),
        (1, 4, f64::INFINITY),
        (1, 4, 0.),
        (50001, 2, 0.1),
        (usize::MAX, 2, 0.1),
    ] {
        assert!(matches!(
            law.midpoint_partition_study(&state, strain, count, factor, tolerance),
            Err(Error::Input(_))
        ));
    }
    assert!(
        law.midpoint_partition_study(&state, [f64::NAN; 6], 1, 2, 1e-3)
            .is_err()
    );
    law.integration = Integration::BackwardEuler;
    assert!(
        law.midpoint_partition_study(&state, strain, 1, 2, 1e-3)
            .is_err()
    );
    law.integration = Integration::Midpoint;
    state.preconsolidation_pressure_kpa = 0.;
    assert!(
        law.midpoint_partition_study(&state, strain, 1, 2, 1e-3)
            .is_err()
    );
    Ok(())
}
