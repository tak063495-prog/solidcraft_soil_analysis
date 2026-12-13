//! Optional vector Aitken relaxation, local to one geostatic Newton solve.
use nalgebra::DVector;

/// A rejected correction, a partition restart or a damped step must not seed
/// the extrapolation. Store the unscaled direction and the weight separately.
#[derive(Default)]
pub(super) struct History {
    last: Option<(DVector<f64>, f64)>,
}

impl History {
    pub(super) fn remember(&mut self, direction: &DVector<f64>, alpha: f64) {
        self.last = (alpha >= 1.).then(|| (direction.clone(), alpha));
    }

    pub(super) fn propose(&mut self, direction: &DVector<f64>) -> f64 {
        let Some((prior, weight)) = self.last.take() else {
            return 1.;
        };
        let p = prior.norm();
        let q = direction.norm();
        // Only accelerate slow contraction in nearly the same direction.
        if !(p > 0. && q >= 0.5 * p && q < 0.995 * p && prior.dot(direction) / (p * q) >= 0.95) {
            return 1.;
        }
        let delta = direction - &prior;
        let squared = delta.dot(&delta);
        let factor = -weight * prior.dot(&delta) / squared;
        if squared > 0. && factor.is_finite() {
            factor.clamp(1., 8.)
        } else {
            1.
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn step(x: f64, y: f64) -> DVector<f64> {
        DVector::from_vec(vec![x, y])
    }

    #[test]
    fn bounded_relaxation_uses_only_the_immediately_preceding_full_step() {
        let mut h = History::default();
        assert_eq!(h.propose(&step(1., 0.)), 1.);
        h.remember(&step(1., 0.), 1.);
        assert_eq!(h.propose(&step(0.75, 0.)), 4.);
        assert_eq!(h.propose(&step(0.75, 0.)), 1.);
        h.remember(&step(0.75, 0.), 4.);
        assert_eq!(h.propose(&step(0.625, 0.)), 8.);
        h.remember(&step(1., 0.), 0.5);
        assert_eq!(h.propose(&step(0.75, 0.)), 1.);
    }

    #[test]
    fn ordinary_search_for_growth_rotation_fast_decay_or_unusable_directions() {
        for q in [
            step(0., 0.),
            step(0.1, 0.),
            step(0.6, 0.6),
            step(-0.9, 0.),
            step(0.999, 0.),
            step(1.2, 0.),
            step(f64::NAN, 0.),
        ] {
            let mut h = History::default();
            h.remember(&step(1., 0.), 1.);
            assert_eq!(h.propose(&q), 1.);
        }
    }
}
