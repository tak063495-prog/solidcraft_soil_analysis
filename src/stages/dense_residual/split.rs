//! Keep a double-word displacement direction through the Newton update.
//! A rounded single vector is *not* the solution tested by this method.
use super::{DMatrix, DVector, Error, Instant, LinearReport, Result, singular, two_sum};

fn residual(
    a: &DMatrix<f64>,
    b: &DVector<f64>,
    hi: &DVector<f64>,
    lo: &DVector<f64>,
) -> DVector<f64> {
    DVector::from_fn(b.len(), |i, _| {
        let (mut sum, mut mid, mut tail) = (b[i], 0., 0.);
        for j in 0..a.ncols() {
            let c = -a[(i, j)];
            if c == 0. {
                continue;
            }
            for x in [hi[j], lo[j]] {
                let p = c * x;
                for term in [p, c.mul_add(x, -p)] {
                    let (s, e) = two_sum(sum, term);
                    let (m, t) = two_sum(mid, e);
                    sum = s;
                    mid = m;
                    tail += t;
                }
            }
        }
        let (s, t) = two_sum(sum, mid);
        s + (t + tail)
    })
}

pub(in crate::stages) fn solve(
    a: &DMatrix<f64>,
    b: &DVector<f64>,
    tolerance: f64,
) -> Result<(DVector<f64>, DVector<f64>, LinearReport)> {
    let started = Instant::now();
    let lu = a.clone().lu();
    let mut hi = lu.solve(b).ok_or_else(singular)?;
    let n = b.len();
    let mut lo = DVector::zeros(n);
    let scale = b.norm().max(1e-30);
    for step in 0..=4 {
        let r = residual(a, b, &hi, &lo);
        let absolute = r.norm();
        let relative = absolute / scale;
        if !scale.is_finite()
            || !relative.is_finite()
            || !hi.iter().chain(lo.iter()).all(|v| v.is_finite())
        {
            return Err(Error::Solve(
                "non-finite split LU direction or residual".into(),
            ));
        }
        if relative <= tolerance {
            let report = LinearReport {
                method: "split_lu".into(),
                dimension: n,
                stored_nonzeros: a.len(),
                iterations: 1 + step,
                restarts: 0,
                true_absolute_residual: Some(absolute),
                coordinate_polish: None,
                true_relative_residual: relative,
                matrix_storage_bytes: a.len() * size_of::<f64>(),
                workspace_storage_bytes: (a.len() + 4 * n) * size_of::<f64>()
                    + n * size_of::<usize>(),
                elapsed_seconds: started.elapsed().as_secs_f64(),
            };
            return Ok((hi, lo, report));
        }
        if step == 4 {
            return Err(Error::Solve(format!(
                "split LU true linear residual {relative:e}"
            )));
        }
        let update = lu.solve(&r).ok_or_else(singular)?;
        for i in 0..n {
            let (s, e) = two_sum(hi[i], update[i]);
            (hi[i], lo[i]) = two_sum(s, e + lo[i]);
        }
    }
    unreachable!()
}

// Merge the two parts only when rounding the new *total* displacement.
// Neither the old iterate nor the projected high part is necessarily larger.
pub(in crate::stages) fn add(
    u: f64,
    weight: f64,
    terms: &[(usize, f64)],
    hi: &DVector<f64>,
    lo: &DVector<f64>,
) -> f64 {
    let (mut sum, mut tail) = (u, 0.);
    for &(i, c) in terms {
        let w = weight * c;
        let p = w * hi[i];
        let (s, t) = two_sum(sum, p);
        sum = s;
        tail += t + w.mul_add(hi[i], -p) + w * lo[i];
    }
    sum + tail
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cancellation_in_both_matrix_product_and_displacement() -> Result<()> {
        let h = 2_f64.powi(-28);
        let a = DMatrix::from_row_slice(2, 2, &[1., 3., 1., 3. + 3. * h]);
        let b = DVector::from_vec(vec![0., 1.]);
        let (hi, lo, report) = solve(&a, &b, 1e-10)?;
        assert!(residual(&a, &b, &hi, &DVector::zeros(2)).norm() > 1e-10);
        assert!(report.true_relative_residual < 1e-15);
        assert_eq!(
            report.true_absolute_residual,
            Some(residual(&a, &b, &hi, &lo).norm())
        );
        // Exact second component is 2^28/3. Its low part must survive cancellation.
        assert!((add(-hi[1], 1., &[(1, 1.)], &hi, &lo) - 2_f64.powi(-26) / 3.).abs() < 1e-22);
        assert!(add(0., 0.5, &[(0, 1.), (1, 3.)], &hi, &lo).abs() < 1e-20);
        Ok(())
    }

    #[test]
    fn invalid_directions_are_not_recovered() {
        let b = DVector::from_element(2, 1.);
        assert!(solve(&DMatrix::zeros(2, 2), &b, 1e-10).is_err());
        let bad = DVector::from_vec(vec![1., f64::NAN]);
        assert!(solve(&DMatrix::identity(2, 2), &bad, 1e-10).is_err());
    }
}
