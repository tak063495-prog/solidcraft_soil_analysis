use soil_fem_3d::{
    Result, elements,
    hydrostatic_volume::{affine_load, wet_shape_volumes},
};

// The reference simplex is sheared so 1, 2 or 3 vertices lie at z=0.
// The horizontal section areas are z²/2, z(1-z), (1-z)²/2 respectively.
fn section(wet: usize, shift: f64) -> Vec<[f64; 3]> {
    let mut p = vec![
        [shift, -shift, 0.],
        [shift + 1., -shift, if wet == 1 { 1. } else { 0. }],
        [shift, 1. - shift, if wet < 3 { 1. } else { 0. }],
        [shift, -shift, 1.],
    ];
    for [i, j] in elements::EDGES {
        p.push(std::array::from_fn(|axis| (p[i][axis] + p[j][axis]) / 2.));
    }
    p
}

fn moments(wet: usize, h: f64) -> (f64, f64, f64) {
    let (a, b, c) = match wet {
        1 => (0., 0., 0.5),
        2 => (0., 1., -1.),
        _ => (0.5, -1., 0.5),
    };
    let volume = h * (a + h * (b / 2. + h * c / 3.));
    let first = h * h * (a / 2. + h * (b / 3. + h * c / 4.));
    let pressure = h * h * (a / 2. + h * (b / 6. + h * c / 12.));
    (volume, first, pressure)
}

fn check_cut(wet: usize, h: f64, shift: f64) -> Result<()> {
    let p = section(wet, shift);
    let (volume, first, pressure) = moments(wet, h);
    for count in [4, 10] {
        let p = &p[..count];
        let check = |name: &str, actual: f64, expected: f64| {
            assert!(
                (actual - expected).abs() <= 2e-13 * expected.abs(),
                "{name}, Tet{count}, wet={wet}, h={h}, shift={shift}, got {actual:e}, expected {expected:e}"
            );
        };
        let f = affine_load(p, h, 10.)?.unwrap();
        for axis in 0..3 {
            let work = p
                .iter()
                .zip(&f)
                .map(|(x, v)| (x[axis] - p[0][axis]) * v[axis])
                .sum::<f64>();
            check("pressure work", -work, 10. * pressure);
        }
        let w = wet_shape_volumes(p, h)?;
        check("volume", w.iter().sum(), volume);
        check(
            "first moment",
            w.iter().zip(p).map(|(v, x)| v * x[2]).sum(),
            first,
        );
    }
    Ok(())
}

#[test]
fn hydrostatic_thin_layers_preserve_work_and_weight() -> Result<()> {
    for wet in [3, 2, 1] {
        for h in [1e-12, 1e-9, 1e-5, 0.125, 0.7, 1. - 1e-12, 1.] {
            check_cut(wet, h, 0.)?;
        }
    }
    Ok(())
}

#[test]
fn hydrostatic_cut_independent_of_horizontal_origin() -> Result<()> {
    for wet in 1..=3 {
        for h in [1e-9, 0.123456, 0.85] {
            check_cut(wet, h, 1_048_576.)?;
        }
    }
    Ok(())
}

// Reverse the height axis (and x to preserve orientation). The two parts
// must reconstruct every nodal volume, including signed Tet10 corner weights.
#[test]
fn complementary_cuts_partition_each_shape_function() -> Result<()> {
    let mut points = vec![
        [0., 0., -0.25],
        [2., 0., 0.125],
        [0., 1., 0.5],
        [0., 0., 1.25],
    ];
    for [i, j] in elements::EDGES {
        points.push(std::array::from_fn(|k| (points[i][k] + points[j][k]) * 0.5));
    }
    let mirrored: Vec<_> = points.iter().map(|&[x, y, z]| [-x, y, -z]).collect();
    for count in [4, 10] {
        for h in [-0.5, -0.25, -0.08, 0.125, 0.4, 0.5, 0.875, 1.25, 2.] {
            let below = wet_shape_volumes(&points[..count], h)?;
            let above = wet_shape_volumes(&mirrored[..count], -h)?;
            for (i, (a, b)) in below.iter().zip(above).enumerate() {
                let mean = if count == 4 {
                    0.25
                } else if i < 4 {
                    -0.05
                } else {
                    0.2
                };
                assert!((a + b - 0.5 * mean).abs() < 2e-15, "h={h}, node={i}");
            }
        }
    }
    Ok(())
}
