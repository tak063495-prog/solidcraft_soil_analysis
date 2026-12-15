//! Pointwise midpoint refinement. Never change a partition inside a global Newton solve.
use super::{Integration, Parameters, State, Update};
use crate::{Error, Result, elastic::Tensor};
use serde::Serialize;

#[derive(Debug, Serialize)]
pub struct PartitionChange {
    pub stress: f64,
    pub pressure: f64,
    pub tangent: f64,
}

#[derive(Debug, Serialize)]
pub struct PartitionAttempt {
    pub substeps: usize,
    pub error: Option<String>,
    pub change: Option<PartitionChange>,
}

#[derive(Debug)]
pub struct PartitionStudy {
    pub attempts: Vec<PartitionAttempt>,
    /// The first finer response meeting all three tests, with the tangent
    /// of that fixed partition. None means the comparison was inconclusive.
    pub selected: Option<(Update, Tensor)>,
}

fn relative(old: &[f64], new: &[f64]) -> Option<f64> {
    let (difference, norm) = old.iter().zip(new).fold((0_f64, 0_f64), |(d, n), (a, b)| {
        (d.hypot(a - b), n.hypot(*b))
    });
    let value = difference / norm;
    (norm > 0. && norm.is_finite() && value.is_finite()).then_some(value)
}

fn changes((a, da): &(Update, Tensor), (b, db): &(Update, Tensor)) -> Option<PartitionChange> {
    Some(PartitionChange {
        stress: relative(
            &a.state.effective_stress_compression_positive_kpa,
            &b.state.effective_stress_compression_positive_kpa,
        )?,
        pressure: relative(
            &[a.state.preconsolidation_pressure_kpa],
            &[b.state.preconsolidation_pressure_kpa],
        )?,
        tangent: relative(da.as_slice(), db.as_slice())?,
    })
}

impl Parameters {
    /// Select a fixed midpoint partition before evaluating a global residual.
    /// Compare the allocated count against half that count when possible.
    /// This prevents repeated evaluations from doubling the same partition.
    /// A failed comparison is never interpreted as convergence.
    pub fn refined_midpoint_substeps(
        &self,
        committed: &State,
        strain: [f64; 6],
        minimum: usize,
        allocated: usize,
    ) -> Result<usize> {
        if minimum == 0 || allocated == 0 {
            return Err(Error::Input("invalid midpoint partition floor".into()));
        }
        if minimum > 50_000 || allocated > 100_000 {
            return Err(Error::Material(
                "midpoint comparison exceeds substep budget".into(),
            ));
        }
        let first = minimum.max(allocated.div_ceil(2));
        let limit = (minimum * 64).max(2 * first).min(100_000);
        let factor = 1usize << (limit / first).ilog2();
        let study = self.midpoint_partition_study(committed, strain, first, factor, 1e-3)?;
        study.selected.map(|(update, _)| update.substeps).ok_or_else(|| {
            Error::Material(format!(
                "midpoint stress, pressure and tangent not resolved at 0.1% through {} substeps",
                first * factor
            ))
        })
    }

    /// Compare consecutive doublings from exactly the same committed state.
    ///
    /// This is a local diagnostic. The change relative to the finer response
    /// is not an error bound. A failed material solve breaks the comparison
    /// chain. An invalid input aborts the study. The tangent excludes the
    /// discrete partition choice, so keep the selected count fixed when
    /// checking it by differences.
    pub fn midpoint_partition_study(
        &self,
        committed: &State,
        strain: [f64; 6],
        initial_steps: usize,
        maximum_factor: usize,
        relative_tolerance: f64,
    ) -> Result<PartitionStudy> {
        if self.integration != Integration::Midpoint
            || initial_steps == 0
            || maximum_factor < 2
            || !maximum_factor.is_power_of_two()
            || initial_steps > 100_000 / maximum_factor
            || !(relative_tolerance > 0. && relative_tolerance.is_finite())
            || !strain.iter().all(|x| x.is_finite())
        {
            return Err(Error::Input("invalid midpoint partition study".into()));
        }
        self.validate_state(committed)?;
        let mut attempts = Vec::new();
        let mut prior = None;
        let mut count = initial_steps;
        while count <= initial_steps * maximum_factor {
            let mut attempt = PartitionAttempt {
                substeps: count,
                change: None,
                error: None,
            };
            match self.implicit_stress_tangent_partition(committed, strain, count) {
                Ok(current) => {
                    attempt.change = prior.as_ref().and_then(|old| changes(old, &current));
                    let passed = attempt.change.as_ref().is_some_and(|d| {
                        d.stress.max(d.pressure).max(d.tangent) <= relative_tolerance
                    });
                    attempts.push(attempt);
                    if passed {
                        return Ok(PartitionStudy {
                            attempts,
                            selected: Some(current),
                        });
                    }
                    prior = Some(current);
                }
                Err(error @ Error::Material(_)) => {
                    attempt.error = Some(error.to_string());
                    attempts.push(attempt);
                    prior = None;
                }
                Err(error) => return Err(error),
            }
            count *= 2;
        }
        Ok(PartitionStudy {
            attempts,
            selected: None,
        })
    }
}
