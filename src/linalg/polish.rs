//! A bounded optional correction for the first sampled candidate after compensation.
//! Evaluate both norms on original rows, including the ordinary CSR summation order.
use super::{CsrMatrix, LinearError, LinearResult, compensated_entry, norm};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoordinatePolishReport {
    pub iteration: usize,
    pub updates: [usize; 4],
    pub original_residual: f64,
    pub trial_residual: f64,
    pub compensated_before: f64,
    pub compensated_after: f64,
    pub used: bool,
}

impl CoordinatePolishReport {
    pub(super) fn workspace_bytes(&self, matrix: &CsrMatrix) -> usize {
        // One candidate, two residuals, scratch for true_residual and a single column.
        let width = matrix
            .row_ptr()
            .windows(2)
            .map(|w| w[1] - w[0])
            .max()
            .unwrap_or(0);
        5 * matrix.pattern.n * size_of::<f64>()
            + width * size_of::<(usize, f64)>()
            + size_of::<Self>()
    }
}

pub(super) struct Polish<'a> {
    pub matrix: &'a CsrMatrix,
    pub rhs: &'a [f64],
    pub iteration: usize,
    pub tolerance: f64,
}

impl Polish<'_> {
    fn row(&self, i: usize, x: &[f64]) -> f64 {
        let m = self.matrix;
        self.rhs[i]
            - (m.row_ptr()[i]..m.row_ptr()[i + 1])
                .map(|p| m.values()[p] * x[m.columns()[p]])
                .sum::<f64>()
    }

    fn precise(&self, i: usize, x: &[f64]) -> f64 {
        compensated_entry(self.matrix, self.rhs[i], i, x).0
    }

    fn check_stop(&self, cancelled: &impl Fn() -> bool) -> LinearResult<()> {
        if cancelled() {
            return Err(LinearError::Cancelled {
                iterations: self.iteration,
            });
        }
        Ok(())
    }

    /// Never publish a partial correction. On no improvement, continue from the
    /// unmodified Krylov candidate, including when the floating-point range is exhausted.
    pub(super) fn apply(
        &self,
        x: &mut Vec<f64>,
        initial: f64,
        cancelled: &impl Fn() -> bool,
    ) -> LinearResult<Option<Box<CoordinatePolishReport>>> {
        self.check_stop(cancelled)?;
        let a = self.matrix;
        let n = x.len();
        let scale = norm(self.rhs).max(f64::MIN_POSITIVE);
        let mut candidate = x.clone();
        let mut precise: Vec<_> = (0..n).map(|i| self.precise(i, x)).collect();
        let mut ordinary: Vec<_> = (0..n).map(|i| self.row(i, x)).collect();
        if !precise.iter().all(|r| r.is_finite()) {
            return Ok(None);
        }
        let before = norm(&precise) / scale;
        let width = a
            .row_ptr()
            .windows(2)
            .map(|w| w[1] - w[0])
            .max()
            .unwrap_or(0);
        let mut column = Vec::with_capacity(width);
        let mut updates = [0; 4];
        for (step, count) in updates.iter_mut().enumerate() {
            for k in 0..n {
                if k % 128 == 0 {
                    self.check_stop(cancelled)?;
                }
                let j = if step % 2 == 0 { k } else { n - 1 - k };
                column.clear();
                let mut projection = 0.;
                let mut square = 0.;
                let mut loss = 0.;
                // from_connectivity creates a symmetric *pattern*. Read each
                // transposed slot explicitly: numerical values need not be symmetric.
                for &i in &a.columns()[a.row_ptr()[j]..a.row_ptr()[j + 1]] {
                    let start = a.row_ptr()[i];
                    let Ok(offset) = a.columns()[start..a.row_ptr()[i + 1]].binary_search(&j)
                    else {
                        return Ok(None);
                    };
                    let v = a.values()[start + offset];
                    if v == 0. {
                        continue;
                    }
                    column.push((i, v));
                    projection += v * precise[i];
                    square += v * v;
                    loss += precise[i] * precise[i] + ordinary[i] * ordinary[i];
                }
                if square == 0. || !square.is_finite() || !loss.is_finite() {
                    continue;
                }
                let old = candidate[j];
                let optimum = old + projection / square;
                let mut best = old;
                for next in [
                    optimum,
                    optimum.next_down(),
                    optimum.next_up(),
                    old.next_down(),
                    old.next_up(),
                ] {
                    if !next.is_finite() || next == old || next == best {
                        continue;
                    }
                    candidate[j] = next;
                    let mut score = 0.;
                    for (pos, &(i, v)) in column.iter().enumerate() {
                        if pos % 256 == 255 {
                            self.check_stop(cancelled)?;
                        }
                        let relative = self.row(i, &candidate);
                        let corrected = precise[i] - v * (next - old);
                        score += relative * relative + corrected * corrected;
                    }
                    if score < loss {
                        best = next;
                        loss = score;
                    }
                }
                candidate[j] = best;
                if best != old {
                    *count += 1;
                    for &(i, _) in &column {
                        ordinary[i] = self.row(i, &candidate);
                        precise[i] = self.precise(i, &candidate);
                    }
                }
            }
        }
        self.check_stop(cancelled)?;
        let Ok(final_ratio) = a.true_residual(&candidate, self.rhs) else {
            return Ok(None);
        };
        for (i, r) in precise.iter_mut().enumerate() {
            *r = self.precise(i, &candidate);
        }
        let after = norm(&precise) / scale;
        if !precise.iter().all(|r| r.is_finite())
            || ![initial, before, final_ratio, after]
                .iter()
                .all(|v| v.is_finite())
        {
            return Ok(None);
        }
        let used = final_ratio < initial
            && after < before
            && final_ratio <= self.tolerance
            && after <= self.tolerance;
        if used {
            *x = candidate;
        }
        Ok(Some(Box::new(CoordinatePolishReport {
            iteration: self.iteration,
            updates,
            original_residual: initial,
            trial_residual: final_ratio,
            compensated_before: before,
            compensated_after: after,
            used,
        })))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::CsrPattern;

    fn system(coupled: bool) -> CsrMatrix {
        let pattern = CsrPattern::from_connectivity(2, [vec![0, 1]]).unwrap();
        let mut a = CsrMatrix::zeros(pattern);
        a.add(0, 0, 1.).unwrap();
        a.add(1, 1, 1.).unwrap();
        if coupled {
            a.add(0, 1, 2.).unwrap();
        }
        a
    }

    #[test]
    fn exact_correction_is_rechecked_on_the_original_matrix() {
        let a = system(false);
        let p = Polish {
            matrix: &a,
            rhs: &[1., 2.],
            iteration: 5,
            tolerance: 1e-12,
        };
        let mut x = vec![0.; 2];
        let report = p.apply(&mut x, 1., &|| false).unwrap().unwrap();
        assert!(report.used);
        assert_eq!(x, p.rhs);
        assert_eq!(report.updates, [2, 0, 0, 0]);
        assert_eq!(report.trial_residual, a.true_residual(&x, p.rhs).unwrap());
        assert_eq!(report.compensated_after, 0.);
        assert_eq!(report.original_residual, report.compensated_before);
    }

    #[test]
    fn improvement_outside_tolerance_leaves_the_krylov_candidate_unchanged() {
        let a = system(true);
        let p = Polish {
            matrix: &a,
            rhs: &[1., 2.],
            iteration: 5,
            tolerance: 1e-12,
        };
        let mut x = vec![0.; 2];
        let report = p.apply(&mut x, 1., &|| false).unwrap().unwrap();
        assert!(!report.used);
        assert!(report.trial_residual < 1. && report.trial_residual > p.tolerance);
        assert_eq!(x, [0.; 2]);
    }

    #[test]
    fn cancel_mid_correction_preserves_the_input_and_iteration() {
        let a = system(false);
        let p = Polish {
            matrix: &a,
            rhs: &[1., 2.],
            iteration: 5,
            tolerance: 1e-12,
        };
        let calls = std::cell::Cell::new(0);
        let mut x = vec![0.; 2];
        let result = p.apply(&mut x, 1., &|| {
            calls.set(calls.get() + 1);
            calls.get() > 2
        });
        assert!(matches!(
            result,
            Err(LinearError::Cancelled { iterations: 5 })
        ));
        assert_eq!(x, [0.; 2]);
    }
}
