use super::*;

fn model() -> Parameters {
    Parameters {
        young_kpa: 100_000.,
        poisson: 0.3,
        cohesion_kpa: 10.,
        friction_deg: 25.,
        dilation_deg: 5.,
        tension_cutoff_kpa: None,
        flow: Flow::NonAssociated,
    }
}

fn isotropic(pressure: f64) -> State {
    State {
        effective_stress_compression_positive_kpa: [pressure, pressure, pressure, 0., 0., 0.],
        plastic_strain_compression_positive: [0.; 6],
        void_ratio: 0.8,
        equivalent_plastic_strain: 0.,
        plastic_work_kpa: 0.,
        last_return: Return::Elastic,
    }
}

fn compare_fresh_paths(
    model: &Parameters,
    from: Option<&Parameters>,
    old: &State,
    de: [f64; 6],
    n: usize,
    h: f64,
) -> Result<Update> {
    let before = serde_json::to_vec(old)?;
    let integrate = |x| match from {
        None => model.integrate_partition(old, x, n),
        Some(p) => model.integrate_transition_partition(p, old, x, n),
    };
    let (update, tangent) = match from {
        None => model.stress_tangent_partition(old, de, n, h),
        Some(p) => model.stress_tangent_transition_partition(p, old, de, n, h),
    }?;
    assert_eq!(
        serde_json::to_vec(&update)?,
        serde_json::to_vec(&integrate(de)?)?
    );
    for j in 0..6 {
        let mut a = de;
        let mut b = de;
        a[j] += h;
        b[j] -= h;
        let left = integrate(a)?.state;
        let right = integrate(b)?.state;
        for i in 0..6 {
            let expected = (left.effective_stress_compression_positive_kpa[i]
                - right.effective_stress_compression_positive_kpa[i])
                / (2. * h);
            assert_eq!(tangent[(i, j)].to_bits(), expected.to_bits(), "({i},{j})");
        }
    }
    assert_eq!(serde_json::to_vec(old)?, before);
    Ok(update)
}

#[test]
fn tangent_matches_separate_perturbations_for_all_flow_families() -> Result<()> {
    for flow in [Flow::NonAssociated, Flow::Associated, Flow::Davis] {
        let mut m = model();
        m.flow = flow;
        if flow == Flow::Associated {
            m.dilation_deg = m.friction_deg;
        }
        for h in [1e-9, 1e-7, 1e-5] {
            let s = isotropic(100.);
            let elastic = compare_fresh_paths(&m, None, &s, [1e-6; 6], 1, h)?;
            assert_eq!(elastic.plastic_substeps, 0);
            let shear =
                compare_fresh_paths(&m, None, &s, [0., 0., 0., 0.004, 0.0004, -0.0003], 7, h)?;
            assert!(shear.plastic_substeps > 0);
        }
    }
    Ok(())
}

#[test]
fn rankine_cutoff_and_transition_keep_their_own_surfaces() -> Result<()> {
    let mut capped = model();
    capped.tension_cutoff_kpa = Some(2.);
    let tension = compare_fresh_paths(
        &capped,
        None,
        &isotropic(0.),
        [-0.0001, 0., 0., 0., 0., 0.],
        3,
        1e-7,
    )?;
    assert!(tension.plastic_substeps > 0);
    let prior = model();
    let old = prior
        .integrate_partition(&isotropic(100.), [0., 0., 0., 0.003, 0., 0.], 4)?
        .state;
    let mut weaker = prior.clone();
    weaker.cohesion_kpa = 6.;
    assert!(weaker.validate_state(&old).is_err());
    let result = compare_fresh_paths(&weaker, Some(&prior), &old, [0.; 6], 2, 1e-7)?;
    assert!(result.plastic_substeps > 0);
    weaker.validate_state(&result.state)
}

#[test]
fn rejected_trials_do_not_change_history_or_relax_input_checks() -> Result<()> {
    let p = model();
    let s = isotropic(0.);
    let original = serde_json::to_vec(&s)?;
    let mut wrong = p.clone();
    wrong.young_kpa += 1.;
    assert!(
        wrong
            .stress_tangent_transition_partition(&p, &s, [0.; 6], 1, 1e-7)
            .is_err()
    );
    for (de, steps, h) in [
        ([0.; 6], 0, 1e-7),
        ([0.; 6], 100_001, 1e-7),
        ([f64::INFINITY; 6], 1, 1e-7),
        ([0.; 6], 1, 1e-10),
        ([0.; 6], 1, f64::NAN),
    ] {
        assert!(p.stress_tangent_partition(&s, de, steps, h).is_err());
        assert!(
            p.stress_tangent_transition_partition(&p, &s, de, steps, h)
                .is_err()
        );
    }
    let mut invalid = s.clone();
    invalid.void_ratio = 0.;
    assert!(
        p.stress_tangent_partition(&invalid, [0.; 6], 1, 1e-7)
            .is_err()
    );
    assert!(
        p.stress_tangent_transition_partition(&p, &invalid, [0.; 6], 1, 1e-7)
            .is_err()
    );
    assert!(
        p.stress_tangent_partition(&s, [1., 1., 1., 0., 0., 0.], 1, 1e-7)
            .is_err()
    );
    assert_eq!(serde_json::to_vec(&s)?, original);
    Ok(())
}
