use soil_fem_3d::{
    Result,
    checkpoint::Checkpoint,
    ground::Ground,
    mesh::Mesh,
    stages::{self, StageCase},
};

fn cell() -> Result<(Mesh, Ground, StageCase)> {
    let mesh = serde_json::from_str(include_str!("../examples/nc-cell-t12-mesh.json"))?;
    let ground = serde_json::from_str(include_str!("../examples/ground-nc-cell.json"))?;
    let mut case: serde_json::Value =
        serde_json::from_str(include_str!("../examples/stages-nc-cell.json"))?;
    case["stages"][2]["initial_increment"] = 0.125.into();
    Ok((mesh, ground, serde_json::from_value(case)?))
}

fn resultant(load: &[f64]) -> [f64; 3] {
    std::array::from_fn(|i| load.chunks_exact(3).map(|v| v[i]).sum())
}
fn close(observed: [f64; 3], expected: [f64; 3]) {
    for (a, b) in observed.into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-6, "{observed:?} versus {expected:?}");
    }
}

#[test]
fn dry_cell_loads_only_the_exposed_side_and_resumes_during_removal() -> Result<()> {
    let (mesh, ground, case) = cell()?;
    let full = stages::solve(&mesh, ground.clone(), case.clone())?;
    assert!(full.complete, "{:?}", full.failure_reason);
    assert_eq!(full.frames.len(), 4);
    for (f, load) in full.frames.iter().zip([
        [1., 0.5, -120.],
        [1., 0.5, -125.],
        [1., 0.5, -120.],
        [0., 0., -110.],
    ]) {
        close(f.applied_force_kn, load);
        close(f.support_reaction_kn, load.map(|v| -v));
        assert!(f.relative_force_residual <= 1e-10);
    }
    assert!(
        full.last_committed
            .excavation_release_load_kn
            .iter()
            .all(|v| *v == 0.)
    );
    assert_eq!(full.frames[2].state.joints, full.last_committed.joints);
    let steps = full
        .geostatic
        .as_ref()
        .unwrap()
        .attempts
        .iter()
        .chain(full.attempts.iter())
        .filter(|a| a.accepted && a.stage != "excavate_upper")
        .count()
        + 1;
    let partial = stages::solve_until(&mesh, ground.clone(), case.clone(), steps)?;
    let c = &partial.last_committed;
    assert_eq!(c.stage_index, 3);
    let x = c.stage_progress;
    assert!(0. < x && x < 1.);
    close(
        resultant(&c.applied_nodal_load_kn),
        [1. - x, 0.5 * (1. - x), -120. + 10. * x],
    );
    close(
        resultant(&c.excavation_release_load_kn),
        [1. - x, 0.5 * (1. - x), -10. * (1. - x)],
    );
    // Altering the pressure must invalidate a previously sealed checkpoint.
    let cp = Checkpoint::seal(&mesh, partial)?;
    let mut changed = case.clone();
    changed.joint_system.as_mut().unwrap().joints[0].exposed_pressure_kpa = None;
    assert!(cp.verify(&mesh, &ground, &changed).is_err());
    let resumed = cp.resume(&mesh, ground, case, None)?;
    assert_eq!(
        serde_json::to_value(&resumed.frames)?,
        serde_json::to_value(&full.frames)?
    );
    Ok(())
}

#[test]
fn inward_cell_preserves_the_lower_corner_and_seam_history() -> Result<()> {
    check_inward_cell(
        include_str!("../examples/nc-cell-t96-inward-mesh.json"),
        96,
        0.0625,
        [
            [-0.201374763, -0.852360175, -1.398815537],
            [-0.250287134, -1.224039837, -1.809442449],
            [-0.229905723, -1.091820952, -1.668377561],
            [-0.144444764, -0.850628708, -1.093713623],
        ],
    )
}

#[test]
fn graded_cell_preserves_local_settlements_through_removal() -> Result<()> {
    check_inward_cell(
        include_str!("../examples/nc-cell-t192-mesh.json"),
        192,
        3. / 64.,
        [
            [-0.147327511, -0.857083323, -1.401635022],
            [-0.183456789, -1.229568267, -1.811486761],
            [-0.168048451, -1.097170560, -1.670249434],
            [-0.104272560, -0.856736589, -1.103495410],
        ],
    )
}

// Regression values in mm at the lowest vertical midside, seam center and
// seam corner. Each set of values applies only to its own discretization.
fn check_inward_cell(
    input: &str,
    elements: usize,
    height: f64,
    expected: [[f64; 3]; 4],
) -> Result<()> {
    let mesh: Mesh = serde_json::from_str(input)?;
    let ground = serde_json::from_str(include_str!("../examples/ground-nc-cell.json"))?;
    let case = serde_json::from_str(include_str!("../examples/stages-nc-cell-inward.json"))?;
    assert_eq!(mesh.tetrahedra10.len(), elements);
    let corner = mesh
        .nodes
        .iter()
        .position(|&x| x == [1., 1., height])
        .unwrap();
    // Only the lower side survives removal. Two nodes share these coordinates.
    let seam = |point: [f64; 3]| {
        *mesh.node_sets["Seam:a"]
            .iter()
            .find(|&&i| mesh.nodes[i] == point)
            .unwrap()
    };
    let probes = [corner, seam([0.5; 3]), seam([1., 1., 0.5])];
    let result = stages::solve(&mesh, ground, case)?;
    assert!(result.complete, "{:?}", result.failure_reason);
    assert_eq!(result.frames.len(), 4);
    for (frame, targets) in result.frames.iter().zip(expected) {
        assert!(frame.relative_force_residual <= 1e-10);
        for (i, z) in probes.into_iter().zip(targets) {
            let actual = 1000. * frame.state.displacement_m[i][2];
            assert!(
                (actual - z).abs() < 1e-6,
                "node {i} got {actual} versus {z}"
            );
        }
    }
    let state = result.last_committed;
    assert_eq!(
        state.active_elements.iter().filter(|&&x| x).count(),
        elements / 2
    );
    assert_eq!(state.joints, result.frames[2].state.joints);
    close(result.frames[3].support_reaction_kn, [0., 0., 110.]);
    Ok(())
}

#[test]
fn reversed_contact_applies_the_specified_pressure_only_to_the_remaining_body() -> Result<()> {
    let (mesh, ground, mut case) = cell()?;
    let seam = &mut case.joint_system.as_mut().unwrap().joints[0];
    std::mem::swap(&mut seam.side_a, &mut seam.side_b);
    seam.exposed_pressure_kpa = Some(98.);
    let full = stages::solve(&mesh, ground, case)?;
    assert!(full.complete, "{:?}", full.failure_reason);
    close(full.frames[2].applied_force_kn, [1., 0.5, -120.]);
    close(full.frames[3].applied_force_kn, [0., 0., -108.]);
    close(full.frames[3].support_reaction_kn, [0., 0., 108.]);
    for &i in &mesh.node_sets["Seam:b"] {
        assert_eq!(
            full.last_committed.applied_nodal_load_kn[3 * i..3 * i + 3],
            [0.; 3]
        );
    }
    Ok(())
}

#[test]
fn rejects_ambiguous_pressures_and_unsupported_water() -> Result<()> {
    let (mesh, mut ground, mut case) = cell()?;
    for v in [-1., f64::NAN, f64::INFINITY] {
        case.joint_system.as_mut().unwrap().joints[0].exposed_pressure_kpa = Some(v);
        assert!(stages::solve(&mesh, ground.clone(), case.clone()).is_err());
    }
    case.joint_system.as_mut().unwrap().joints[0].exposed_pressure_kpa = Some(100.);
    ground.initialization.water_level_m = Some(0.25);
    assert!(stages::solve(&mesh, ground.clone(), case.clone()).is_err());
    ground.initialization.water_level_m = None;
    case.boundary
        .as_mut()
        .unwrap()
        .surface_loads
        .push(serde_json::from_value(
            serde_json::json!({"kind":"pressure","face_set":"Seam:a","pressure_kpa":10.}),
        )?);
    let failure = stages::solve(&mesh, ground, case).unwrap_err().to_string();
    assert!(failure.contains("overlaps"), "{failure}");
    Ok(())
}
