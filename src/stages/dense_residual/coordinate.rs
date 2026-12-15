//! Cyclic coordinate minimization of ||b - A x||₂ on a rejected dense solve.
use super::{DVector, System, extended_residual};

pub(super) fn polish(system: &System<'_>, x: &mut DVector<f64>) -> (usize, f64, f64) {
    sweep(system, x, false)
}

/// A second pass only on rejected systems. Treat the two independent residual
/// evaluations as two right hand sides for the same correction. Their mean
/// minimizes the sum of squared linearized residuals. Require both tests to pass.
pub(super) fn polish_both(system: &System<'_>, x: &mut DVector<f64>) -> (usize, f64, f64) {
    sweep(system, x, true)
}

fn sweep(system: &System<'_>, x: &mut DVector<f64>, paired: bool) -> (usize, f64, f64) {
    // Scaling each search direction cancels algebraically in its projection and
    // avoids overflow or underflow when forming squared column norms.
    let columns: Vec<_> = system
        .a
        .column_iter()
        .map(|column| {
            let scale = column.amax();
            let norm_squared = if scale.is_finite() && scale > 0. {
                column.iter().map(|v| (v / scale).powi(2)).sum()
            } else {
                0.
            };
            (scale, norm_squared)
        })
        .collect();
    const MAX_SWEEPS: usize = 64;
    let mut sweep = 0;
    loop {
        sweep += 1;
        let mut r = extended_residual(system.a, x, system.b);
        if paired {
            let ordinary = system.b - system.a * &*x;
            r *= 0.5;
            r.axpy(0.5, &ordinary, 1.);
        }
        let mut changed = false;
        for (j, column) in system.a.column_iter().enumerate() {
            let (scale, norm_squared) = columns[j];
            if norm_squared == 0. {
                continue;
            }
            let dot: f64 = column.iter().zip(&r).map(|(a, ri)| (a / scale) * ri).sum();
            let step = (dot / norm_squared) / scale;
            let candidate = x[j] + step;
            let applied = candidate - x[j];
            if applied != 0. && applied.is_finite() && candidate.is_finite() {
                x[j] = candidate;
                r.axpy(-applied, &column, 1.);
                changed = true;
            }
        }
        let (absolute, residual) = system.residuals(x);
        if paired && residual.is_finite() && residual <= system.tolerance {
            let accurate = extended_residual(system.a, x, system.b).norm();
            let ratio = accurate / system.scale;
            if !ratio.is_finite() || ratio > system.tolerance {
                if !changed || !ratio.is_finite() || sweep == MAX_SWEEPS {
                    return (sweep, accurate, ratio);
                }
                continue;
            }
        }
        if !changed || !residual.is_finite() || residual <= system.tolerance || sweep == MAX_SWEEPS
        {
            return (sweep, absolute, residual);
        }
    }
}
