//! Read-only predictions for a closed interface on a linear elastic bulk.
use super::{Model, State};
use crate::{
    Error, Result,
    joint_law::{PointState, Status},
};
use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
use serde::Serialize;

/// Estimated coarse minus fine history errors, in quadrature order.
#[derive(Debug, Serialize)]
pub struct ContactForecast {
    pub slip_errors_m: Vec<[f64; 3]>,
    pub dissipation_errors_kpa_m: Vec<f64>,
    pub slip_budget_m: f64,
    pub dissipation_budget_kpa_m: f64,
    /// Offset from the parent with zero-based contact point index.
    pub friction_event: Option<(f64, usize)>,
}

/// Dense contact response. Rebuild whenever stiffness, constraints, contact
/// layout, or the prescribed displacement rate changes.
pub struct ClosedForecaster<'a> {
    model: &'a Model,
    response: DMatrix<f64>,
    imposed: DVector<f64>,
}

fn input(s: &str) -> Error {
    Error::Input(format!("closed JOINT forecast: {s}"))
}
fn traction(state: &State) -> DVector<f64> {
    DVector::from_iterator(
        3 * state.points.len(),
        state.points.iter().flat_map(|p| p.traction_kpa),
    )
}

impl Model {
    /// Condense the bulk once. K excludes contact forces. Rows of P span the
    /// free displacement space. Lift is the displacement per unit of progress.
    /// No varying external load or evolving bulk history is represented.
    pub fn closed_forecaster(
        &self,
        k: &DMatrix<f64>,
        p: &DMatrix<f64>,
        lift: &DVector<f64>,
    ) -> Result<ClosedForecaster<'_>> {
        let n = self.positions.len() * 3;
        let m = self.points.len() * 3;
        if m == 0
            || k.shape() != (n, n)
            || p.ncols() != n
            || p.nrows() > n
            || lift.len() != n
            || !k
                .iter()
                .chain(p.iter())
                .chain(lift.iter())
                .all(|x| x.is_finite())
        {
            return Err(input("invalid bulk operator or load"));
        }
        let mut c = DMatrix::<f64>::zeros(m, n);
        for (i, point) in self.points.iter().enumerate() {
            for &(node, w) in &point.coefficients {
                for axis in 0..3 {
                    c[(3 * i + axis, 3 * node + axis)] += w;
                }
            }
        }
        let influence = if p.nrows() == 0 {
            DMatrix::zeros(m, n)
        } else {
            let reduced = p * k * p.transpose();
            let action = reduced
                .clone()
                .lu()
                .solve(p)
                .ok_or_else(|| input("singular reduced stiffness"))?;
            let residual = (&reduced * &action - p).norm();
            if !residual.is_finite() || residual > 1e-10 * p.norm() {
                return Err(input("inaccurate bulk response"));
            }
            &c * p.transpose() * action
        };
        let mut response = -&influence * c.transpose();
        for (i, point) in self.points.iter().enumerate() {
            response
                .columns_mut(3 * i, 3)
                .scale_mut(point.info.weight_m2);
        }
        let imposed = c * lift - influence * (k * lift);
        if !response.iter().chain(imposed.iter()).all(|x| x.is_finite()) {
            return Err(input("nonfinite condensed operator"));
        }
        Ok(ClosedForecaster {
            model: self,
            response,
            imposed,
        })
    }
}

impl ClosedForecaster<'_> {
    fn solve(&self, blocks: &[Matrix3<f64>], rhs: &DVector<f64>) -> Result<DVector<f64>> {
        let mut t = DMatrix::identity(rhs.len(), rhs.len());
        for (i, d) in blocks.iter().enumerate() {
            let product = self.response.columns(3 * i, 3) * d;
            for j in 0..3 {
                for k in 0..rhs.len() {
                    t[(k, 3 * i + j)] -= product[(k, j)];
                }
            }
        }
        let x = t
            .clone()
            .lu()
            .solve(rhs)
            .ok_or_else(|| input("singular contact tangent"))?;
        let residual = (t * &x - rhs).norm();
        if !x.iter().all(|v| v.is_finite())
            || !residual.is_finite()
            || residual > 1e-10 * rhs.norm()
        {
            return Err(input("inaccurate contact correction"));
        }
        Ok(x)
    }

    fn rate(&self, points: &[PointState]) -> Result<DVector<f64>> {
        if points.len() != self.model.points.len() {
            return Err(input("point count differs"));
        }
        let mut options = Vec::new();
        for (s, p) in points.iter().zip(&self.model.points) {
            let mat = &self.model.configuration.joints[p.material].material;
            mat.validate_state(s)?;
            let n = Vector3::from(s.normal);
            let q = Vector3::from(s.traction_kpa);
            let normal = q.dot(&n);
            let tau = q - normal * n;
            let mag = tau.norm();
            let mu = mat.friction_coefficient;
            let margin = mag + mu * normal;
            let tol = 32. * f64::EPSILON * mag.max(1.);
            if normal >= 0.
                || mu <= 0.
                || s.status == Status::Open
                || (Vector3::from(p.info.normal) - n).norm() > 1e-10
                || margin > tol
                || (s.status == Status::Slip && margin.abs() > tol)
            {
                return Err(input("inconsistent parent, normal, or open point"));
            }
            let unit = if mag > 0. {
                tau / mag
            } else {
                Vector3::zeros()
            };
            let kn = mat.normal_stiffness_kpa_m;
            let kt = mat.tangential_stiffness_kpa_m;
            let stick = kt * Matrix3::identity() + (kn - kt) * n * n.transpose();
            let outward = kt * unit + mu * kn * n;
            options.push((
                stick,
                stick - unit * outward.transpose(),
                outward,
                mag > 0. && margin.abs() <= tol,
            ));
        }
        let mut active: Vec<_> = points.iter().map(|p| p.status == Status::Slip).collect();
        for _ in 0..=points.len() {
            let blocks: Vec<_> = options
                .iter()
                .zip(&active)
                .map(|(pair, on)| if *on { pair.1 } else { pair.0 })
                .collect();
            let rate = self.solve(&blocks, &self.imposed)?;
            let mut stable = true;
            for (i, pair) in options.iter().enumerate() {
                let next = pair.3 && pair.2.dot(&rate.fixed_rows::<3>(3 * i)) > 0.;
                stable &= active[i] == next;
                active[i] = next;
            }
            if stable {
                return Ok(rate);
            }
        }
        Err(input("outgoing active set did not stabilize"))
    }

    fn endpoint(
        &self,
        parent: &State,
        start: &State,
        rate: &DVector<f64>,
        h: f64,
    ) -> Result<State> {
        let config = &self.model.configuration;
        let control = config
            .global_step_control
            .as_ref()
            .and_then(|g| g.path_error.as_ref())
            .ok_or_else(|| input("path error settings required"))?;
        let mut jump = rate * h;
        for corrected in [false, true] {
            let mut out = State {
                lifecycle: Vec::new(),
                points: Vec::with_capacity(start.points.len()),
            };
            let mut blocks = Vec::new();
            for (i, p) in self.model.points.iter().enumerate() {
                let mat = &config.joints[p.material].material;
                let old = &start.points[i];
                let target: [f64; 3] =
                    (Vector3::from(parent.points[i].jump_m) + jump.fixed_rows::<3>(3 * i)).into();
                let minimum =
                    if control.contact_history_bisection && old.accumulated_plastic_slip_m > 0. {
                        8
                    } else {
                        1
                    };
                let count = mat
                    .partition(old, target, config.maximum_increment_m)?
                    .max(minimum)
                    .max(control.minimum_contact_substeps.unwrap_or(1));
                if (Vector3::from(target) - Vector3::from(old.jump_m) + old.elastic_jump())
                    .dot(&Vector3::from(old.normal))
                    >= 0.
                {
                    return Err(input("trial leaves closed contact"));
                }
                out.points
                    .push(mat.integrate_partition(old, target, count)?);
                if !corrected {
                    blocks.push(mat.semismooth_tangent(old, target, count)?);
                }
            }
            if corrected {
                return Ok(out);
            }
            let defect =
                &self.imposed * h - &jump + &self.response * (traction(&out) - traction(parent));
            jump += self.solve(&blocks, &defect)?;
        }
        unreachable!()
    }
    /// All contacts must be active and closed. Estimates do not change state
    /// or replace the solver's actual step-doubling checks.
    pub fn predict(
        &self,
        points: &[PointState],
        h: f64,
        base: f64,
        minimum: f64,
    ) -> Result<ContactForecast> {
        if ![h, base, minimum].iter().all(|v| v.is_finite() && *v > 0.) || h > base * (1. + 1e-12) {
            return Err(input("invalid width or progress resolution"));
        }
        let global = self
            .model
            .configuration
            .global_step_control
            .as_ref()
            .ok_or_else(|| input("global step control required"))?;
        global.validate(base, minimum)?;
        let ctl = global
            .path_error
            .as_ref()
            .ok_or_else(|| input("path error settings required"))?;
        if !ctl.semismooth_contact || !ctl.resolve_slip_path || !ctl.localize_friction_events {
            return Err(input("semismooth resolved friction path required"));
        }
        let rate = self.rate(points)?;
        let old = State {
            lifecycle: Vec::new(),
            points: points.to_vec(),
        };
        let coarse = self.endpoint(&old, &old, &rate, h)?;
        let middle = self.endpoint(&old, &old, &rate, h * 0.5)?;
        let fine = self.endpoint(&old, &middle, &rate, h)?;
        let mut slip_errors_m: Vec<[f64; 3]> = Vec::new();
        let mut dissipation_errors_kpa_m = Vec::new();
        for (a, b) in coarse.points.iter().zip(&fine.points) {
            slip_errors_m.push(std::array::from_fn(|j| {
                a.plastic_slip_m[j] - b.plastic_slip_m[j]
            }));
            dissipation_errors_kpa_m
                .push(a.plastic_dissipation_kpa_m - b.plastic_dissipation_kpa_m);
        }
        let friction_event = self.model.friction_event_fraction(
            [&old, &middle, &fine],
            h,
            (base / 64.).max(minimum),
            Some(minimum),
            ctl.one_sided_reclosure,
        );
        let slip_budget_m = base * base * ctl.slip_scale_m;
        let dissipation_budget_kpa_m = base * base * ctl.dissipation_scale_kpa_m;
        if ![slip_budget_m, dissipation_budget_kpa_m]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
            || !slip_errors_m
                .iter()
                .flatten()
                .chain(&dissipation_errors_kpa_m)
                .all(|v| v.is_finite())
        {
            return Err(input("invalid predicted errors or budgets"));
        }
        Ok(ContactForecast {
            slip_errors_m,
            dissipation_errors_kpa_m,
            slip_budget_m,
            dissipation_budget_kpa_m,
            friction_event,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{mesh::Mesh, stages::StageCase};

    const BASE: f64 = 1. / 1024.;
    const MIN: f64 = BASE / 65536.;

    fn model() -> Result<Model> {
        let mesh: Mesh = serde_json::from_str(include_str!("../examples/joint-column-mesh.json"))?;
        let case: StageCase =
            serde_json::from_str(include_str!("../examples/stages-joint-column.json"))?;
        let mut config = case.joint_system.unwrap();
        config.global_step_control =
            Some(serde_json::from_value(serde_json::json!({"path_error":{
              "slip_scale_m":1e-4,"dissipation_scale_kpa_m":1e-2,
              "event_proposal":true,"semismooth_contact":true,
              "localize_friction_events":true,"resolve_slip_path":true,
              "minimum_contact_substeps":4,"contact_history_bisection":true
            }}))?);
        Model::new(&mesh, config)
    }

    fn compressed(m: &Model) -> Result<Vec<PointState>> {
        m.initial_state()?
            .points
            .into_iter()
            .map(|s| {
                let target = -1e-4 * Vector3::from(s.normal);
                m.configuration.joints[0]
                    .material
                    .integrate_partition(&s, target.into(), 4)
            })
            .collect()
    }

    fn fixed(m: &Model, rate: [f64; 3]) -> Result<ClosedForecaster<'_>> {
        let n = 3 * m.positions.len();
        let mut lift = DVector::zeros(n);
        for p in &m.points {
            for &(node, w) in &p.coefficients {
                if w > 0. {
                    lift.fixed_rows_mut::<3>(3 * node)
                        .copy_from(&Vector3::from(rate));
                }
            }
        }
        m.closed_forecaster(&DMatrix::identity(n, n), &DMatrix::zeros(0, n), &lift)
    }

    #[test]
    fn prescribed_shear_finds_analytic_event_without_mutation() -> Result<()> {
        let m = model()?;
        let points = compressed(&m)?;
        let original = points.clone();
        let obs = fixed(&m, [0.3, 0., 0.])?;
        // 100 kPa compression: yield at kt*0.3*h = 30 kPa.
        let a = obs.predict(&points, BASE, BASE, MIN)?;
        let (offset, gp) = a.friction_event.unwrap();
        assert!((offset - 0.0005).abs() < 1e-14 && gp < points.len());
        assert!(a.slip_errors_m.iter().flatten().all(|v| v.abs() < 1e-16));
        assert!(a.dissipation_errors_kpa_m.iter().all(|v| v.abs() < 1e-14));
        assert_eq!(a.slip_budget_m, BASE * BASE * 1e-4);
        let b = obs.predict(&points, BASE * 0.25, BASE, MIN)?;
        assert!(b.friction_event.is_none());
        assert_eq!(points, original);
        Ok(())
    }

    #[test]
    fn refuses_opening_invalid_parents_or_invalid_steps() -> Result<()> {
        let m = model()?;
        let mut points = compressed(&m)?;
        let normal = Vector3::from(points[0].normal);
        let opening = fixed(&m, normal.into())?;
        assert!(opening.predict(&points, BASE, BASE, MIN).is_err());
        let obs = fixed(&m, [0.; 3])?;
        assert!(obs.predict(&points, BASE, BASE, MIN).is_ok());
        for h in [f64::NAN, 0., 2. * BASE] {
            assert!(obs.predict(&points, h, BASE, MIN).is_err());
        }
        assert!(obs.predict(&points[1..], BASE, BASE, MIN).is_err());
        assert!(
            obs.predict(&m.initial_state()?.points, BASE, BASE, MIN)
                .is_err()
        );
        points[0].status = Status::Slip;
        assert!(obs.predict(&points, BASE, BASE, MIN).is_err());
        Ok(())
    }

    #[test]
    fn condensed_response_matches_one_free_dof() -> Result<()> {
        let m = model()?;
        let n = 3 * m.positions.len();
        let k = DMatrix::identity(n, n) * 2.;
        let lift = DVector::zeros(n);
        let mut p = DMatrix::zeros(1, n);
        assert!(m.closed_forecaster(&k, &p, &lift).is_err());
        let (node, weight) = m.points[0].coefficients[0];
        p[(0, 3 * node)] = 1.;
        let obs = m.closed_forecaster(&k, &p, &lift)?;
        assert!(
            (obs.response[(0, 0)] + 0.5 * weight * weight * m.points[0].info.weight_m2).abs()
                < 1e-14
        );
        p[(0, 3 * node)] = f64::INFINITY;
        assert!(m.closed_forecaster(&k, &p, &lift).is_err());
        assert!(
            m.closed_forecaster(&k, &DMatrix::zeros(0, n - 1), &lift)
                .is_err()
        );
        Ok(())
    }
}
