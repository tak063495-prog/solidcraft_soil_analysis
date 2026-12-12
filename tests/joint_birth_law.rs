use nalgebra::Vector3;
use soil_fem_3d::{Result, joint_law::Material};
#[test]
fn inherited_energy_work_and_stress_free_reference_obey_independent_increments() -> Result<()> {
    let m = Material {
        normal_stiffness_kpa_m: 1e6,
        tangential_stiffness_kpa_m: 2e5,
        friction_coefficient: 0.3,
    };
    let reference = [0.02, -0.01, 0.03];
    let initial = m.birth([0., 0., 1.], reference, [12., 5., -100.])?;
    assert_eq!(initial.plastic_slip_m, [0.; 3]);
    assert_eq!(initial.accumulated_plastic_slip_m, 0.);
    assert_eq!(initial.plastic_dissipation_kpa_m, 0.);
    assert_eq!(initial.numerical_dissipation_kpa_m, 0.);
    assert_eq!(initial.endpoint_work_kpa_m, 0.);
    let mut s = initial.clone();
    for increment in [
        [1e-5, -2e-5, -1e-5],
        [-1e-5, 2e-5, 0.],
        [0.003, 0.001, -1e-4],
        [0.003, 0.001, 0.001],
    ] {
        s = m.integrate(
            &s,
            std::array::from_fn(|a| reference[a] + increment[a]),
            1e-5,
        )?;
        let balance = initial.birth.as_ref().unwrap().initial_energy_kpa_m + s.endpoint_work_kpa_m
            - m.energy(&s)
            - s.plastic_dissipation_kpa_m
            - s.numerical_dissipation_kpa_m;
        assert!(balance.abs() < 1e-10);
    }
    assert_eq!(s.traction_kpa, [0.; 3]);
    let b = m.birth([0., 0., 1.], reference, [0.; 3])?;
    let compressed = m.integrate(
        &b,
        [reference[0], reference[1], reference[2] - 50. / 1e6],
        1e-5,
    )?;
    assert!((compressed.traction_kpa[2] + 50.).abs() < 1e-8);
    assert!(Vector3::from(compressed.plastic_slip_m).norm() == 0.);
    assert!(m.birth([0., 0., 1.], reference, [0., 0., 1.]).is_err());
    assert!(m.birth([0., 0., 1.], reference, [31., 0., -100.]).is_err());
    Ok(())
}

#[test]
fn tilted_birth_uses_the_offset_for_open_tangents_and_keeps_the_parent_on_error() -> Result<()> {
    let m = Material {
        normal_stiffness_kpa_m: 1e6,
        tangential_stiffness_kpa_m: 2e5,
        friction_coefficient: 0.3,
    };
    let n = Vector3::new(0.6, 0., 0.8);
    for distance in [-0.01, 0.01] {
        let parent = m.birth(n.into(), (distance * n).into(), [-60., 5., -80.])?;
        let saved = parent.clone();
        let offset = Vector3::from(parent.birth.as_ref().unwrap().elastic_offset_m);
        let open = offset + 1e-4 * n;
        let closed = offset - 1e-4 * n;
        // Both raw normal jumps have the same sign, but the elastic gaps differ.
        assert!(open.dot(&n) * closed.dot(&n) > 0.);
        for count in [1, 8, 50_000] {
            let k = m.semismooth_tangent(&parent, open.into(), count)?;
            assert!(k.iter().all(|v| v.to_bits() == 0));
            let k = m.semismooth_tangent(&parent, closed.into(), count)?;
            assert!((n.dot(&(k * n)) - m.normal_stiffness_kpa_m).abs() < 1e-7);
        }
        for count in [0, 50_001] {
            assert!(m.semismooth_tangent(&parent, open.into(), count).is_err());
        }
        // The normal energy overflows only after successful substeps.
        let extreme = -1.5e148 * n;
        assert!(
            m.integrate_partition(&parent, (0.5 * extreme).into(), 4)
                .is_ok()
        );
        assert!(m.integrate_partition(&parent, extreme.into(), 8).is_err());
        assert_eq!(parent, saved);
    }
    Ok(())
}
