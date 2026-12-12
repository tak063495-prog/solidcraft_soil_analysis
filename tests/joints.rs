use nalgebra::{DVector, Vector3};
use soil_fem_3d::{
    Result, boundary,
    checkpoint::Checkpoint,
    ground::Ground,
    joints,
    mesh::Mesh,
    stages::{self, StageCase},
};

fn fixture(quadratic: bool) -> Result<(Mesh, joints::Model)> {
    let mesh: Mesh = serde_json::from_str(include_str!("../examples/joint-column-mesh.json"))?;
    let mesh = if quadratic {
        mesh.elevate_straight()?
    } else {
        mesh
    };
    let case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
    let model = joints::Model::new(&mesh, case.joint_system.unwrap())?;
    Ok((mesh, model))
}

#[test]
fn opposing_tri3_tri6_transfer_three_direction_traction_work_and_moment() -> Result<()> {
    for quadratic in [false, true] {
        let (mesh, model) = fixture(quadratic)?;
        let upper: std::collections::BTreeSet<_> = mesh
            .region_ids
            .iter()
            .enumerate()
            .filter(|(_, r)| **r == 2)
            .flat_map(|(ei, _)| mesh.cell_nodes(ei))
            .collect();
        let u: Vec<_> = mesh
            .nodes
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let rigid = [0.003 - 0.002 * p[1], -0.004 + 0.002 * p[0], 0.001];
                if upper.contains(&i) {
                    std::array::from_fn(|a| rigid[a] + [0.00005, 0.00004, -0.0001][a])
                } else {
                    rigid
                }
            })
            .collect();
        let active = vec![true; mesh.tetrahedra.len()];
        let evaluated = model.evaluate(&model.initial_state()?, &u, &active, None, true)?;
        assert!((model.layout().iter().map(|p| p.weight_m2).sum::<f64>() - 1.).abs() < 1e-12);
        assert!(
            evaluated
                .report
                .resultant_internal_force_kn
                .iter()
                .all(|x| x.abs() < 1e-10)
        );
        assert!(
            evaluated
                .report
                .resultant_internal_moment_kn_m
                .iter()
                .all(|x| x.abs() < 1e-10)
        );
        let work: f64 = evaluated
            .internal_kn
            .iter()
            .zip(u.iter().flatten())
            .map(|(f, u)| f * u)
            .sum();
        let expected = 1e6 * 1e-8 + 2e5 * (0.00005_f64.powi(2) + 0.00004_f64.powi(2));
        assert!((work - expected).abs() < 1e-12);
        assert!((evaluated.report.elastic_energy_kn_m - expected / 2.).abs() < 1e-12);
        for p in &evaluated.report.points {
            assert!((p.normal_pressure_kpa - 100.).abs() < 1e-9);
        }
        model.validate_state(&evaluated.state, &u, &active)?;
        let archived =
            model.evaluate(&evaluated.state, &u, &vec![false; active.len()], None, true)?;
        assert_eq!(archived.state, evaluated.state);
        assert!(archived.internal_kn.iter().all(|x| *x == 0.));
        assert!(archived.tangent.is_empty());
    }
    Ok(())
}

#[test]
fn interface_assembly_tangent_matches_independent_direction_and_rejects_bad_layouts() -> Result<()>
{
    let (mesh, model) = fixture(true)?;
    let mut u = vec![[0.; 3]; mesh.nodes.len()];
    for &n in &mesh.node_sets["Seam:b"] {
        u[n] = [0.001, 0.0004, -0.0001];
    }
    let initial = model.initial_state()?;
    let active = vec![true; mesh.tetrahedra.len()];
    let evaluation = model.evaluate(&initial, &u, &active, None, true)?;
    let direction: Vec<[f64; 3]> = mesh
        .nodes
        .iter()
        .enumerate()
        .map(|(i, p)| [0.2 + (i as f64).sin(), -0.1 + p[0], 0.3 - p[1]])
        .collect();
    let h = 2e-8;
    let mut plus = u.clone();
    let mut minus = u.clone();
    for n in 0..u.len() {
        for a in 0..3 {
            plus[n][a] += h * direction[n][a];
            minus[n][a] -= h * direction[n][a];
        }
    }
    let p = model.evaluate(&initial, &plus, &active, None, false)?;
    let m = model.evaluate(&initial, &minus, &active, None, false)?;
    let fd = DVector::from_iterator(
        3 * u.len(),
        p.internal_kn
            .iter()
            .zip(&m.internal_kn)
            .map(|(a, b)| (a - b) / (2. * h)),
    );
    let mut predicted = DVector::zeros(fd.len());
    for (g, h, k) in evaluation.tangent {
        predicted[g] += k * direction[h / 3][h % 3];
    }
    assert!((&predicted - &fd).norm() / fd.norm() < 1e-7);
    assert!(model.evaluate(&initial, &u, &[], None, false).is_err());
    let mut bad = initial.clone();
    bad.points[0].normal = [1., 0., 0.];
    assert!(model.validate_state(&bad, &u, &active).is_err());
    let mut bad_mesh = mesh.clone();
    bad_mesh
        .face_sets
        .insert("Seam:b".into(), bad_mesh.face_sets["Seam:a"].clone());
    assert!(joints::Model::new(&bad_mesh, model.configuration.clone()).is_err());
    // Shared DOFs are not a contact interface.
    let uncut: Mesh = serde_json::from_str(include_str!("../examples/mc-column-mesh.json"))?;
    assert!(joints::Model::new(&uncut, model.configuration.clone()).is_err());
    Ok(())
}

#[test]
fn default_recontact_uses_centered_tangent_and_preserves_outputs() -> Result<()> {
    let (mesh, mut model) = fixture(false)?;
    let initial = model.initial_state()?;
    let active = vec![true; mesh.tetrahedra.len()];
    let counts = vec![1; initial.points.len()];
    let side_b = &mesh.node_sets["Seam:b"];
    let jumps = |x, z| {
        let mut u = vec![[0.; 3]; mesh.nodes.len()];
        for &node in side_b {
            u[node] = [x, 0., z];
        }
        u
    };
    let open = model
        .evaluate(&initial, &jumps(0., 0.00025), &active, Some(&counts), false)?
        .state;
    let h = model.configuration.tangent_step_m;
    let target = jumps(0.002, 0.);
    let legacy = model.evaluate(&open, &target, &active, Some(&counts), true)?;
    let plus = model.evaluate(&open, &jumps(0.002, h), &active, Some(&counts), false)?;
    let minus = model.evaluate(&open, &jumps(0.002, -h), &active, Some(&counts), false)?;
    let centered = DVector::from_iterator(
        target.len() * 3,
        plus.internal_kn
            .iter()
            .zip(&minus.internal_kn)
            .map(|(p, m)| (p - m) / (2. * h)),
    );
    let mut predicted = DVector::zeros(centered.len());
    for &(row, column, value) in &legacy.tangent {
        if column % 3 == 2 && side_b.contains(&(column / 3)) {
            predicted[row] += value;
        }
    }
    assert!(centered.norm() > 0.);
    assert!((&predicted - &centered).norm() / centered.norm() < 1e-10);

    model.configuration.global_step_control = Some(serde_json::from_value(serde_json::json!({
        "path_error": { "semismooth_contact": false, "slip_scale_m": 1e-4, "dissipation_scale_kpa_m": 1e-2 }
    }))?);
    let disabled = model.evaluate(&open, &target, &active, Some(&counts), true)?;
    assert_eq!(disabled.tangent, legacy.tangent);
    model
        .configuration
        .global_step_control
        .as_mut()
        .unwrap()
        .path_error
        .as_mut()
        .unwrap()
        .semismooth_contact = true;
    let enabled = model.evaluate(&open, &target, &active, Some(&counts), true)?;
    assert_ne!(enabled.tangent, legacy.tangent);
    for value in [disabled, enabled] {
        assert_eq!(value.state, legacy.state);
        assert_eq!(value.internal_kn, legacy.internal_kn);
        assert_eq!(
            serde_json::to_vec(&value.report)?,
            serde_json::to_vec(&legacy.report)?
        );
    }
    Ok(())
}

fn coupled(mcc: bool) -> Result<(Mesh, Ground, StageCase)> {
    let (mesh, _) = fixture(true)?;
    let ground = serde_json::from_str(if mcc {
        include_str!("../examples/ground-joint-mcc.json")
    } else {
        include_str!("../examples/ground-joint-mc.json")
    })?;
    let mut case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
    case.verification_reject_once_stages = vec!["shear".into(), "open".into(), "reverse".into()];
    Ok((mesh, ground, case))
}

#[test]
fn global_joint_closure_sliding_opening_recontact_cutback_and_restart() -> Result<()> {
    for mcc in [false, true] {
        let (mesh, ground, case) = coupled(mcc)?;
        let full = stages::solve(&mesh, ground.clone(), case.clone())?;
        assert!(full.complete, "mcc={mcc}: {:?}", full.failure_reason);
        eprintln!(
            "mcc={mcc}: {} attempts; rejected {:?}",
            full.attempts.len(),
            full.attempts
                .iter()
                .filter(|a| !a.accepted)
                .map(|a| (
                    &a.stage,
                    a.progress_from,
                    a.progress_to,
                    a.rejected_trial_joint_slip_changed,
                    &a.reason
                ))
                .collect::<Vec<_>>()
        );
        assert_eq!(full.schema, "soil-fem-stage-result/9");
        let slip = full
            .frames
            .iter()
            .flat_map(|f| &f.state.joints.as_ref().unwrap().points)
            .map(|p| p.accumulated_plastic_slip_m)
            .fold(0., f64::max);
        assert!(slip > 1e-5, "mcc={mcc}: slip={slip}");
        let opened = &full
            .frames
            .iter()
            .find(|f| f.name == "open")
            .unwrap()
            .joint_results
            .as_ref()
            .unwrap();
        assert!(
            opened
                .points
                .iter()
                .all(|p| p.opening_m > 1e-6 && p.normal_pressure_kpa == 0.),
            "mcc={mcc}: open gaps {:?}",
            opened.points.iter().map(|p| p.gap_m).collect::<Vec<_>>()
        );
        let closed = full
            .frames
            .iter()
            .find(|f| f.name == "recontact")
            .unwrap()
            .joint_results
            .as_ref()
            .unwrap();
        assert!(
            closed
                .points
                .iter()
                .all(|p| p.normal_pressure_kpa > 1. && p.opening_m == 0.)
        );
        assert!(
            full.frames
                .iter()
                .all(|f| f.force_balance_error_kn.iter().all(|x| x.abs() < 1e-6))
        );
        assert!(full.frames.iter().all(|f| {
            f.global_moment_balance_error_kn_m
                .unwrap()
                .iter()
                .all(|x| x.abs() < 1e-6)
        }));
        assert!(full.attempts.iter().any(|a| !a.accepted
            && a.rejected_trial_joint_slip_changed
            && a.committed_state_unchanged_on_rejection));
        let mut clean = case.clone();
        clean.verification_reject_once_stages.clear();
        let mut stages = serde_json::to_value(&clean.stages)?;
        for s in stages.as_array_mut().unwrap() {
            if ["shear", "open", "reverse"].contains(&s["name"].as_str().unwrap()) {
                let step = s["initial_increment"]
                    .as_f64()
                    .unwrap_or(case.settings.initial_increment);
                s["initial_increment"] = serde_json::json!(step / 2.);
            }
        }
        clean.stages = serde_json::from_value(stages)?;
        let fresh = stages::solve(&mesh, ground.clone(), clean)?;
        assert!(fresh.complete);
        assert_eq!(
            serde_json::to_value(&fresh.last_committed)?,
            serde_json::to_value(&full.last_committed)?
        );
        let geo = full
            .geostatic
            .as_ref()
            .unwrap()
            .attempts
            .iter()
            .filter(|a| a.accepted)
            .count();
        let shear = full
            .attempts
            .iter()
            .filter(|a| a.stage == "shear" && a.accepted)
            .count();
        let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), geo + shear + 1)?;
        let sealed = Checkpoint::seal(&mesh, partial)?;
        let restored: Checkpoint = serde_json::from_slice(&serde_json::to_vec(&sealed)?)?;
        let resumed = restored.resume(&mesh, ground.clone(), case.clone(), None)?;
        assert_eq!(
            serde_json::to_value(&resumed.frames)?,
            serde_json::to_value(&full.frames)?
        );
        let mut partial =
            stages::solve_until(&mesh, ground.clone(), case.clone(), geo + shear + 1)?;
        partial.last_committed.joints.as_mut().unwrap().points[0].traction_kpa[2] += 1.;
        assert!(
            Checkpoint::seal(&mesh, partial)?
                .resume(&mesh, ground, case, None)
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn contact_normal_points_from_side_a_into_side_b() -> Result<()> {
    let (mesh, model) = fixture(true)?;
    let owners = boundary::surface_owners(&mesh);
    for p in model.layout() {
        assert!((Vector3::from(p.normal) - Vector3::new(0., 0., 1.)).norm() < 1e-12);
        assert_ne!(p.owner_a, p.owner_b);
    }
    assert!(
        mesh.face_sets["Seam:a"]
            .iter()
            .all(|f| owners[f].len() == 1)
    );
    Ok(())
}

#[test]
fn excavation_of_contact_side_archives_history_and_releases_only_its_old_force() -> Result<()> {
    let (mesh, ground, mut case) = coupled(false)?;
    case.verification_reject_once_stages = vec!["excavate_upper".into()];
    case.stages = serde_json::from_value(
        serde_json::json!([{"kind":"excavate","name":"excavate_upper","bodies":["UpperClay"],"remaining_surface_pressure_kpa":0.}]),
    )?;
    let run = stages::solve(&mesh, ground, case)?;
    assert!(run.complete, "{:?}", run.failure_reason);
    assert!(run.excavation_audits[0].zero_release_relative_force_residual < 1e-8);
    assert!(
        run.frames[0]
            .joint_results
            .as_ref()
            .unwrap()
            .points
            .iter()
            .any(|p| p.normal_pressure_kpa > 10.)
    );
    assert!(
        run.frames[1]
            .joint_results
            .as_ref()
            .unwrap()
            .points
            .iter()
            .all(|p| !p.active)
    );
    assert_eq!(run.frames[0].state.joints, run.frames[1].state.joints);
    assert!(
        run.last_committed
            .excavation_release_load_kn
            .iter()
            .all(|x| *x == 0.)
    );
    assert!(run.frames[1].relative_force_residual < 1e-8);
    Ok(())
}

#[test]
fn tri6_contact_rule_is_explicit_and_validated() -> Result<()> {
    use joints::ContactQuadrature::{Duffy, Symmetric};
    let raw: Mesh = serde_json::from_str(include_str!("../examples/joint-column-mesh.json"))?;
    let mesh = raw.elevate_straight()?;
    let case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
    let mut c = case.joint_system.unwrap();
    let original = joints::Model::new(&mesh, c.clone())?;
    let value = serde_json::to_value(&c)?;
    assert!(value.get("contact_quadrature").is_none());
    for invalid in [
        serde_json::json!({"kind":"uniform","order":4}),
        serde_json::json!({"kind":"symmetric","order":4, "unexpected":0}),
        serde_json::json!({"kind":"symmetric"}),
    ] {
        let mut input = value.clone();
        input["contact_quadrature"] = invalid;
        assert!(serde_json::from_value::<joints::Configuration>(input).is_err());
    }
    for invalid in [
        Duffy { order: 3 },
        Symmetric { order: 25 },
        Symmetric { order: usize::MAX },
    ] {
        c.contact_quadrature = Some(invalid);
        assert!(joints::Model::new(&mesh, c.clone()).is_err());
    }
    c.contact_quadrature = Some(Duffy { order: 4 });
    assert!(joints::Model::new(&raw, c.clone()).is_err());
    let explicit = joints::Model::new(&mesh, c.clone())?;
    assert_eq!(
        serde_json::to_vec(&original.layout())?,
        serde_json::to_vec(&explicit.layout())?
    );
    c.contact_quadrature = Some(Duffy { order: 10 });
    assert_eq!(joints::Model::new(&mesh, c.clone())?.point_count(), 200);
    c.contact_quadrature = Some(Symmetric { order: 4 });
    let next = joints::Model::new(&mesh, c)?;
    assert_eq!(next.point_count(), 96);
    assert!(
        next.evaluate(
            &original.initial_state()?,
            &vec![[0.; 3]; mesh.nodes.len()],
            &vec![true; mesh.tetrahedra.len()],
            None,
            false
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn symmetric_tri6_curved_face_preserves_normal_and_weighted_work() -> Result<()> {
    let raw: Mesh = serde_json::from_str(include_str!("../examples/joint-column-mesh.json"))?;
    let mut mesh = raw.elevate_straight()?;
    let slope = 0.07;
    // A quadratic shear is exactly representable by Tet10. The paired face
    // z = 0.5 + slope*x*y has vector area (-slope*y, -slope*x, 1) dx dy.
    for p in &mut mesh.nodes {
        p[2] += slope * p[0] * p[1];
    }
    let case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
    let mut c = case.joint_system.unwrap();
    for order in [4, 8, 24] {
        c.contact_quadrature = Some(joints::ContactQuadrature::Symmetric { order });
        let model = joints::Model::new(&mesh, c.clone())?;
        assert_eq!(model.point_count(), 6 * order * order);
        let mut resultant = Vector3::<f64>::zeros();
        for p in model.layout() {
            let [x, y, z] = p.position_m;
            let n = Vector3::from(p.normal);
            assert!((z - (0.5 + slope * x * y)).abs() < 1e-13);
            assert!((n - Vector3::new(-slope * y, -slope * x, 1.).normalize()).norm() < 1e-13);
            assert!(p.weight_m2 > 0.);
            for side in [&p.nodes_a, &p.nodes_b] {
                let interpolated = side
                    .iter()
                    .zip(&p.shape)
                    .fold(Vector3::zeros(), |sum, (&node, &weight)| {
                        sum + Vector3::from(mesh.nodes[node]) * weight
                    });
                assert!((interpolated - Vector3::from(p.position_m)).norm() < 1e-13);
            }
            resultant += n * (p.weight_m2 * x * x * y * y * y);
        }
        let expected = Vector3::new(-slope / 15., -slope / 16., 1. / 12.);
        assert!((resultant - expected).norm() < 1e-13);
    }
    Ok(())
}

#[test]
fn symmetric_tri6_history_is_invariant_to_cyclic_relabeling() -> Result<()> {
    let raw: Mesh = serde_json::from_str(include_str!("../examples/joint-column-mesh.json"))?;
    let mesh = raw.elevate_straight()?;
    let mut other = mesh.clone();
    // Both side-A faces in this fixture use local corners 1, 2, 3.
    // Rotate those corners while keeping the outward orientation and
    // permuting all six VTK edge nodes along with their endpoints.
    for tet in &mut other.tetrahedra {
        tet[1..].rotate_left(1);
    }
    for tet in &mut other.tetrahedra10 {
        *tet = [0, 2, 3, 1, 6, 9, 7, 4, 5, 8].map(|i| tet[i]);
    }
    let case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
    let mut c = case.joint_system.unwrap();
    c.contact_quadrature = Some(joints::ContactQuadrature::Symmetric { order: 6 });
    let a = joints::Model::new(&mesh, c.clone())?;
    let b = joints::Model::new(&other, c)?;
    assert_eq!(a.point_count(), 216);
    let layout = a.layout();
    assert!(
        layout
            .iter()
            .zip(b.layout())
            .all(|(p, q)| p.nodes_a != q.nodes_a)
    );
    for (p, q) in layout.iter().zip(b.layout()) {
        assert_eq!(p.position_m, q.position_m);
        assert_eq!(p.weight_m2, q.weight_m2);
        assert_eq!(p.normal, q.normal);
        for (i, node) in p.nodes_a.iter().enumerate() {
            let j = q.nodes_a.iter().position(|n| n == node).unwrap();
            assert_eq!(p.nodes_b[i], q.nodes_b[j]);
            assert_eq!(p.shape[i], q.shape[j]);
        }
    }
    let weight: f64 = layout.iter().map(|p| p.weight_m2).sum();
    assert!((weight - 1.).abs() < 1e-12);
    let active = vec![true; mesh.tetrahedra.len()];
    let mut sa = a.initial_state()?;
    let mut sb = b.initial_state()?;
    let mut slip = false;
    for factor in [0.25, 1., 0.5, -1.] {
        let mut u = vec![[0.; 3]; mesh.nodes.len()];
        for &n in &mesh.node_sets["Seam:b"] {
            let [x, y, _] = mesh.nodes[n];
            u[n] = [
                factor * (x + 0.3 * y) * 0.0004,
                0.0001 * factor * y,
                -0.0001,
            ];
        }
        let left = a.evaluate(&sa, &u, &active, None, true)?;
        let right = b.evaluate(&sb, &u, &active, None, true)?;
        assert_eq!(left.state, right.state);
        assert_eq!(left.internal_kn, right.internal_kn);
        assert_eq!(left.tangent, right.tangent);
        slip |= left.report.plastic_dissipation_kn_m > 0.;
        sa = left.state;
        sb = right.state;
    }
    assert!(slip);
    Ok(())
}

#[test]
fn prescribed_stage_targets_survive_reversal_unloading_and_restart() -> Result<()> {
    check_prescribed_stage_targets(0.25)?;
    // Ten decimal increments leave progress one ULP below 1 without snapping.
    check_prescribed_stage_targets(0.1)
}

fn check_prescribed_stage_targets(increment: f64) -> Result<()> {
    let mesh: Mesh = serde_json::from_str(include_str!(
        "../examples/joint-water-column-tet10-mesh.json"
    ))?;
    let ground: Ground =
        serde_json::from_str(include_str!("../examples/ground-joint-water-mc.json"))?;
    let mut case: StageCase =
        serde_json::from_str(include_str!("../examples/stages-joint-water-cycle.json"))?;
    case.verification_reject_once_stages.clear();
    case.settings.initial_increment = increment;
    // All three endpoints round differently if evaluated as start+(end-start).
    case.stages = serde_json::from_value(serde_json::json!([
        {"kind":"boundary","name":"prime","target_factor":-0.1},
        {"kind":"boundary","name":"reversal","target_factor":0.04},
        {"kind":"pressure","name":"high","target_pressure_kpa":20.0},
        {"kind":"pressure","name":"residual","target_pressure_kpa":0.04},
        {"kind":"hydrostatic_water","name":"lower","target_level_m":0.04}
    ]))?;
    let run = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(run.complete, "{:?}", run.failure_reason);
    assert_eq!(run.frames.len(), 6);
    for (i, frame) in run.frames.iter().enumerate().skip(1) {
        let state = &frame.state;
        assert_eq!(state.stage_progress, 1.);
        assert_eq!(state.boundary_factor, if i == 1 { -0.1 } else { 0.04 });
        assert_eq!(state.surface_pressure_kpa, [0., 0., 0., 20., 0.04, 0.04][i]);
        assert_eq!(
            state.hydrostatic_water_level_m,
            Some(if i == 5 { 0.04 } else { 0.75 })
        );
    }
    let geo = run
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .filter(|a| a.accepted)
        .count();
    let mut accepted = geo;
    for stage in ["prime", "reversal", "high", "residual", "lower"] {
        let n = run
            .attempts
            .iter()
            .filter(|a| a.accepted && a.stage == stage)
            .count();
        assert_eq!(n, if increment == 0.25 { 4 } else { 10 });
        // Resume inside the stage, then immediately after a completed stage.
        for count in [accepted + 1, accepted + n] {
            if stage == "lower" && count == accepted + n {
                continue;
            }
            let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), count)?;
            let checkpoint = Checkpoint::seal(&mesh, partial)?;
            let parsed: Checkpoint = serde_json::from_slice(&serde_json::to_vec(&checkpoint)?)?;
            let resumed = parsed.resume(&mesh, ground.clone(), case.clone(), None)?;
            assert_eq!(
                serde_json::to_value(&resumed.frames)?,
                serde_json::to_value(&run.frames)?
            );
        }
        accepted += n;
    }
    Ok(())
}
