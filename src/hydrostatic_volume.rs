//! Exact -integral grad(N) p for affine Tet4/Tet10 hydrostatic water.
//! Material quadrature and displayed GP pressures are deliberately separate.
use crate::{Error, Result, elements};
use nalgebra::{Matrix3, Vector3};

/// None means a curved Tet10: retain its existing isoparametric GP rule.
/// The caller must validate the element before taking this affine shortcut.
pub fn affine_load(points: &[[f64; 3]], level: f64, gamma: f64) -> Result<Option<Vec<[f64; 3]>>> {
    if ![4, 10].contains(&points.len())
        || !points.iter().flatten().all(|x| x.is_finite())
        || !level.is_finite()
        || !gamma.is_finite()
        || gamma < 0.
    {
        return Err(Error::Input(
            "invalid affine hydrostatic volume data".into(),
        ));
    }
    let Some((v, inverse)) = affine_geometry(points)? else {
        return Ok(None);
    };
    let cells = wet_cells(v, level);
    let g: [Vector3<f64>; 4] = std::array::from_fn(|i| {
        inverse.transpose()
            * if i == 0 {
                Vector3::repeat(-1.)
            } else {
                Vector3::ith(i - 1, 1.)
            }
    });
    let mut integral_p = 0.;
    let mut integral_pl = [0.; 4];
    for (cell, volume) in cells {
        let p = cell.map(|x| gamma * x.depth);
        let l = cell.map(|x| x.l);
        let sum_p = p.iter().sum::<f64>();
        integral_p += volume * sum_p / 4.;
        for (i, value) in integral_pl.iter_mut().enumerate() {
            *value += volume / 20.
                * (sum_p * l.iter().map(|a| a[i]).sum::<f64>()
                    + (0..4).map(|j| p[j] * l[j][i]).sum::<f64>());
        }
    }
    let mut force = vec![[0.; 3]; points.len()];
    for i in 0..4 {
        force[i] = (-g[i]
            * if points.len() == 4 {
                integral_p
            } else {
                4. * integral_pl[i] - integral_p
            })
        .into();
    }
    if points.len() == 10 {
        for (k, [i, j]) in elements::EDGES.into_iter().enumerate() {
            force[k + 4] = (-4. * (integral_pl[i] * g[j] + integral_pl[j] * g[i])).into();
        }
    }
    if !force.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Solve(
            "non-finite affine hydrostatic volume force".into(),
        ));
    }
    Ok(Some(force))
}

type AffineGeometry = ([Vector3<f64>; 4], Matrix3<f64>);
fn affine_geometry(points: &[[f64; 3]]) -> Result<Option<AffineGeometry>> {
    let v: [Vector3<f64>; 4] = std::array::from_fn(|i| Vector3::from(points[i]));
    let jac = Matrix3::from_columns(&[v[1] - v[0], v[2] - v[0], v[3] - v[0]]);
    let inverse = jac
        .try_inverse()
        .filter(|_| jac.determinant() > 0.)
        .ok_or_else(|| Error::Input("positive affine hydrostatic tetrahedron required".into()))?;
    if points.len() == 10 {
        let scale = (1..4).map(|i| (v[i] - v[0]).norm()).fold(0., f64::max);
        for (k, [i, j]) in elements::EDGES.into_iter().enumerate() {
            if (Vector3::from(points[k + 4]) - (v[i] + v[j]) / 2.).norm()
                > 32. * f64::EPSILON * scale
            {
                return Ok(None);
            }
        }
    }
    Ok(Some((v, inverse)))
}

#[derive(Clone, Copy)]
struct Vertex {
    // Parent barycentric coordinates; an intersection has exactly zero depth.
    l: [f64; 4],
    depth: f64,
}

// Work in the parent simplex. In particular, neither subtract a dry corner
// from a nearly equal full-cell integral nor round a short cut edge to the
// horizontal map coordinates. Each subvolume is a product of edge fractions.
fn wet_cells(v: [Vector3<f64>; 4], level: f64) -> Vec<([Vertex; 4], f64)> {
    let volume = Matrix3::from_columns(&[v[1] - v[0], v[2] - v[0], v[3] - v[0]]).determinant() / 6.;
    let corners: [Vertex; 4] = std::array::from_fn(|i| {
        let mut l = [0.; 4];
        l[i] = 1.;
        Vertex {
            l,
            depth: level - v[i][2],
        }
    });
    let mut order = [0, 1, 2, 3];
    order.sort_by_key(|&i| corners[i].depth < 0.);
    let wet = order.partition_point(|&i| corners[i].depth >= 0.);
    let [i, j, k, m] = order;
    let [a, b, c, d] = order.map(|index| corners[index]);
    let cut = |low: usize, high: usize| {
        let span = v[high][2] - v[low][2];
        let mut l = [0.; 4];
        // Compute both fractions directly, even if one is close to one.
        l[low] = -corners[high].depth / span;
        l[high] = corners[low].depth / span;
        Vertex { l, depth: 0. }
    };
    match wet {
        0 => Vec::new(),
        1 => {
            let (x, y, z) = (cut(i, j), cut(i, k), cut(i, m));
            vec![([a, x, y, z], volume * x.l[j] * y.l[k] * z.l[m])]
        }
        2 => {
            let (x, y, z, w) = (cut(i, k), cut(i, m), cut(j, k), cut(j, m));
            vec![
                ([a, b, x, y], volume * x.l[k] * y.l[m]),
                ([b, x, y, z], volume * x.l[i] * y.l[m] * z.l[k]),
                ([b, y, z, w], volume * y.l[i] * z.l[k] * w.l[m]),
            ]
        }
        3 => {
            let (x, y, z) = (cut(i, m), cut(j, m), cut(k, m));
            vec![
                ([a, b, c, x], volume * x.l[m]),
                ([b, c, x, y], volume * x.l[i] * y.l[m]),
                ([c, x, y, z], volume * x.l[i] * y.l[j] * z.l[m]),
            ]
        }
        _ => vec![([a, b, c, d], volume)],
    }
}

/// Integrals of the parent shape functions below the level. In particular
/// their sum is the submerged volume even for quadratic shape functions.
pub fn wet_shape_volumes(points: &[[f64; 3]], level: f64) -> Result<Vec<f64>> {
    if ![4, 10].contains(&points.len())
        || !level.is_finite()
        || !points.iter().flatten().all(|v| v.is_finite())
    {
        return Err(Error::Input(
            "invalid two-region placement tetrahedron or water level".into(),
        ));
    }
    let (v, _) = affine_geometry(points)?.ok_or_else(|| {
        Error::Input("two-region placement requires straight-sided tetrahedra".into())
    })?;
    let mut weights = vec![0.; points.len()];
    for (cell, volume) in wet_cells(v, level) {
        let l = cell.map(|x| x.l);
        let first: [f64; 4] = std::array::from_fn(|i| l.iter().map(|a| a[i]).sum());
        let second = |i: usize, j: usize| {
            (first[i] * first[j] + l.iter().map(|a| a[i] * a[j]).sum::<f64>()) / 20.
        };
        for i in 0..4 {
            let mean = first[i] / 4.;
            weights[i] += volume
                * if points.len() == 4 {
                    mean
                } else {
                    2. * second(i, i) - mean
                };
        }
        if points.len() == 10 {
            for (k, [i, j]) in elements::EDGES.into_iter().enumerate() {
                weights[4 + k] += 4. * volume * second(i, j);
            }
        }
    }
    if !weights.iter().all(|x| x.is_finite()) {
        return Err(Error::Solve("non-finite wet shape integral".into()));
    }
    Ok(weights)
}
