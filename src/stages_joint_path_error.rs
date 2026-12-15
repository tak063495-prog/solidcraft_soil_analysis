//! Opt-in step doubling of GLOBAL equilibria. The refined path is retained only by explicit selection.
use super::*;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PathErrorAudit {
    /// Initial residual ratios for re-solved coarse, midpoint and fine endpoints.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub endpoint_rebalance_from: Option<[Option<f64>; 3]>,
    pub midpoint_progress: f64,
    pub base_increment: f64,
    pub actual_increment: f64,
    pub slip_budget_m: f64,
    pub dissipation_budget_kpa_m: f64,
    pub maximum_slip_error_m: f64,
    pub maximum_dissipation_error_kpa_m: f64,
    pub slip_errors_m: Vec<[f64; 3]>,
    pub dissipation_errors_kpa_m: Vec<f64>,
    pub old_status: Vec<crate::joint_law::Status>,
    pub midpoint_status: Vec<crate::joint_law::Status>,
    pub coarse_status: Vec<crate::joint_law::Status>,
    pub fine_status: Vec<crate::joint_law::Status>,
    pub hidden_midpoint_switch_points: usize,
    pub endpoint_disagreement_points: usize,
    pub midpoint_relative_force_residual: f64,
    pub fine_relative_force_residual: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coarse_linear_solves: Option<Vec<LinearReport>>,
    pub midpoint_linear_solves: Vec<LinearReport>,
    pub fine_linear_solves: Vec<LinearReport>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proposed_increment: Option<f64>,
    /// Diagnostic coordinate and zero-based GP index on the two-half-step path.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_gap_zero: Option<(f64, usize)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub friction_event_target: Option<(f64, usize)>,
    pub reject: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub arc_correction: bool,
}

impl PathErrorAudit {
    fn retained_statuses(&self, test: impl Fn(&[crate::joint_law::Status]) -> bool) -> bool {
        !self.old_status.is_empty()
            && [&self.old_status, &self.midpoint_status, &self.fine_status]
                .into_iter()
                .all(|row| row.len() == self.old_status.len() && test(row))
    }

    fn fully_closed(&self) -> bool {
        self.retained_statuses(|row| !row.contains(&crate::joint_law::Status::Open))
    }

    fn limit_next_increment(&mut self, minimum: f64) {
        let proposed = next_increment(self, minimum);
        self.proposed_increment = Some(proposed.min((0.5 * self.base_increment).max(minimum)));
    }

    /// Only the retained two-half-step path determines contact. Preserve smaller
    /// proposals, including those already shortened by the slip error estimate.
    pub(super) fn cap_closed_increment(&mut self, minimum: f64) {
        if self.fully_closed() {
            self.limit_next_increment(minimum);
        }
    }

    /// A sticking or open point at any of the three retained states disables this cap.
    pub(super) fn cap_sliding_increment(&mut self, minimum: f64) {
        if self.retained_statuses(|row| {
            row.iter()
                .all(|s| matches!(s, crate::joint_law::Status::Slip))
        }) {
            self.limit_next_increment(minimum);
        }
    }

    /// Only called after acceptance. Keep the audit and the saved next step in sync.
    pub(super) fn weight_closed_slip(&mut self, end: f64, minimum: f64) {
        let Some(proposal) = self.proposed_increment else {
            return;
        };
        let slip = 4. * (self.maximum_slip_error_m / self.slip_budget_m);
        let work = self.maximum_dissipation_error_kpa_m / self.dissipation_budget_kpa_m;
        if slip <= work
            || slip <= 0.
            || !slip.is_finite()
            || !work.is_finite()
            || !self.fully_closed()
        {
            return;
        }
        // Fit equal pieces to the next prescribed load coordinate. Never grow
        // the existing proposal or alter any acceptance budget.
        let base = self.base_increment;
        let remaining = crate::joints::GlobalStepControl::next(end, base, base) - end;
        let desired = 0.9 * self.actual_increment / slip.sqrt();
        let pieces = (remaining / desired).round().max(1.);
        self.proposed_increment = Some(proposal.min((remaining / pieces).max(minimum)));
    }

    pub(super) fn rejection_reason(&self) -> &'static str {
        if self.arc_correction {
            "joint_arc_length_corrector"
        } else {
            "joint_global_path_error_cutback"
        }
    }
}

impl Model<'_> {
    pub(super) fn trial_with_path_error(
        &self,
        old: &Committed,
        target: Target,
        settings: &Settings,
    ) -> Result<(Trial, Option<PathErrorAudit>)> {
        let Some(control) = self
            .case
            .joint_system
            .as_ref()
            .and_then(|j| j.global_step_control.as_ref())
            .and_then(|c| c.path_error.as_ref())
        else {
            return self.trial(old, target, settings).map(|t| (t, None));
        };
        // The opt-in scope is a fixed-domain, fixed-water Boundary load path.
        // Interpolate INPUT loads and prescribed boundary factors, never solutions.
        if self.case.is_mixed_mcc()
            || target.active != old.active_elements
            || target.water_level != old.hydrostatic_water_level_m
            || target.pore_pressure_kpa != old.pore_pressure_kpa
            || target.joint_water != old.joint_water
            || target.anchor_control.is_some()
        {
            return Err(Error::Input("JOINT path error control requires a fixed domain and water field without anchor control".into()));
        }
        let start = if target.stage == old.stage_index {
            old.stage_progress
        } else {
            0.
        };
        let h = target.progress - start;
        let base = if target.stage == 0 {
            settings.initial_increment
        } else {
            self.case.stages[target.stage - 1].step(settings)
        };
        if h <= 0. || !h.is_finite() {
            return Err(Error::Input("invalid JOINT path error interval".into()));
        }
        let mut midpoint = target.clone();
        midpoint.progress = start + h * 0.5;
        if midpoint.progress == start || midpoint.progress == target.progress {
            return Err(Error::Solve(
                "JOINT path error midpoint exhausted floating point resolution".into(),
            ));
        }
        midpoint.boundary_factor =
            old.boundary_factor + (target.boundary_factor - old.boundary_factor) * 0.5;
        midpoint.pressure =
            old.surface_pressure_kpa + (target.pressure - old.surface_pressure_kpa) * 0.5;
        midpoint.load = old
            .applied_nodal_load_kn
            .iter()
            .zip(&target.load)
            .map(|(a, b)| a + (b - a) * 0.5)
            .collect();
        let old_release = if target.stage == 0 {
            &old.geostatic_release_load_kn
        } else {
            &old.excavation_release_load_kn
        };
        if old_release.len() != target.release.len() {
            return Err(Error::Input(
                "JOINT path error release dimension mismatch".into(),
            ));
        }
        midpoint.release = old_release
            .iter()
            .zip(&target.release)
            .map(|(a, b)| a + (b - a) * 0.5)
            .collect();
        let midpoint_progress = midpoint.progress;
        // Restart from the immutable parent, including its material and contact
        // history. Only the corrected midpoint becomes the fine trial's parent.
        // 1e-10 is the independent equilibrium solve's endpoint target in P1.
        let endpoint = |parent: &Committed, load: Target| -> Result<(Trial, Option<f64>)> {
            if !control.reequilibrate_endpoints {
                return self.trial(parent, load, settings).map(|t| (t, None));
            }
            let initial = self.trial(parent, load.clone(), settings)?;
            if initial.residual <= 1e-10 {
                return Ok((initial, None));
            }
            let mut corrector = settings.clone();
            corrector.relative_force_tolerance = corrector.relative_force_tolerance.min(1e-10);
            let mut corrected = self.trial(parent, load, &corrector)?;
            let mut reports = initial.linear_solves;
            reports.append(&mut corrected.linear_solves);
            corrected.linear_solves = reports;
            let mut predictors = initial.contact_predictors;
            predictors.append(&mut corrected.contact_predictors);
            corrected.contact_predictors = predictors;
            corrected.iterations += initial.iterations;
            Ok((corrected, Some(initial.residual)))
        };
        let (coarse, coarse_from) = endpoint(old, target.clone())?;
        let (half, half_from) = endpoint(old, midpoint)?;
        let (fine, fine_from) = endpoint(&half.state, target)?;
        let a = old
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing JOINT history".into()))?;
        let b = half
            .state
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing midpoint JOINT history".into()))?;
        let c = coarse
            .state
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing coarse JOINT history".into()))?;
        let d = fine
            .state
            .joints
            .as_ref()
            .ok_or_else(|| Error::Input("missing fine JOINT history".into()))?;
        if [b.points.len(), c.points.len(), d.points.len()]
            .iter()
            .any(|n| *n != a.points.len())
        {
            return Err(Error::Input("JOINT path error point count changed".into()));
        }
        let slip_errors_m: Vec<[f64; 3]> = c
            .points
            .iter()
            .zip(&d.points)
            .map(|(c, d)| std::array::from_fn(|i| c.plastic_slip_m[i] - d.plastic_slip_m[i]))
            .collect();
        let dissipation_errors_kpa_m: Vec<f64> = c
            .points
            .iter()
            .zip(&d.points)
            .map(|(c, d)| c.plastic_dissipation_kpa_m - d.plastic_dissipation_kpa_m)
            .collect();
        // Infinity norms have a fixed GP/component traversal and no parallel reduction.
        let maximum_slip_error_m = slip_errors_m
            .iter()
            .flatten()
            .map(|x| x.abs())
            .fold(0., f64::max);
        let maximum_dissipation_error_kpa_m = dissipation_errors_kpa_m
            .iter()
            .map(|x| x.abs())
            .fold(0., f64::max);
        let slip_budget_m = (base * base) * control.slip_scale_m;
        let dissipation_budget_kpa_m = (base * base) * control.dissipation_scale_kpa_m;
        let finite = slip_errors_m
            .iter()
            .flatten()
            .chain(dissipation_errors_kpa_m.iter())
            .all(|x| x.is_finite());
        if !finite {
            return Err(Error::Solve("nonfinite JOINT path error estimate".into()));
        }
        let hidden_midpoint_switch_points = a
            .points
            .iter()
            .zip(&b.points)
            .zip(&c.points)
            .filter(|((a, b), c)| a.status == c.status && a.status != b.status)
            .count();
        let endpoint_disagreement_points = c
            .points
            .iter()
            .zip(&d.points)
            .filter(|(c, d)| c.status != d.status)
            .count();
        let mut audit = PathErrorAudit {
            endpoint_rebalance_from: control.reequilibrate_endpoints.then_some([
                coarse_from,
                half_from,
                fine_from,
            ]),
            midpoint_progress,
            base_increment: base,
            actual_increment: h,
            slip_budget_m,
            dissipation_budget_kpa_m,
            maximum_slip_error_m,
            maximum_dissipation_error_kpa_m,
            slip_errors_m,
            dissipation_errors_kpa_m,
            old_status: a.points.iter().map(|p| p.status.clone()).collect(),
            midpoint_status: b.points.iter().map(|p| p.status.clone()).collect(),
            coarse_status: c.points.iter().map(|p| p.status.clone()).collect(),
            fine_status: d.points.iter().map(|p| p.status.clone()).collect(),
            hidden_midpoint_switch_points,
            endpoint_disagreement_points,
            midpoint_relative_force_residual: half.residual,
            fine_relative_force_residual: fine.residual,
            midpoint_linear_solves: half.linear_solves,
            coarse_linear_solves: control
                .resolve_slip_path
                .then(|| coarse.linear_solves.clone()),
            fine_linear_solves: fine.linear_solves.clone(),
            proposed_increment: None,
            first_gap_zero: None,
            friction_event_target: None,
            arc_correction: false,
            reject: maximum_slip_error_m > slip_budget_m
                || maximum_dissipation_error_kpa_m > dissipation_budget_kpa_m,
        };
        if control.event_proposal {
            let mut fraction = 1.;
            if audit.reject || control.event_comparison.is_some() {
                for (i, ((left, mid), right)) in
                    a.points.iter().zip(&b.points).zip(&d.points).enumerate()
                {
                    let within_budget = audit.slip_errors_m[i]
                        .iter()
                        .all(|v| v.abs() <= slip_budget_m)
                        && audit.dissipation_errors_kpa_m[i].abs() <= dissipation_budget_kpa_m;
                    if within_budget && control.event_comparison.is_none() {
                        continue;
                    }
                    let n = nalgebra::Vector3::from(left.normal);
                    let gaps = [left, mid, right].map(|point| n.dot(&point.elastic_jump()));
                    for (j, pair) in gaps.windows(2).enumerate() {
                        if (pair[0] > 0.) != (pair[1] > 0.) {
                            let root = (j as f64 + pair[0] / (pair[0] - pair[1])) * 0.5;
                            if !within_budget {
                                fraction = f64::min(fraction, root);
                            }
                            let position = start + h * root;
                            if control.event_comparison.is_some()
                                && audit.first_gap_zero.is_none_or(|(best, _)| position < best)
                            {
                                audit.first_gap_zero = Some((position, i));
                            }
                        }
                    }
                }
            }
            let ratio = (maximum_slip_error_m / slip_budget_m)
                .max(maximum_dissipation_error_kpa_m / dissipation_budget_kpa_m);
            let next = if audit.reject {
                let locate = control.event_comparison
                    != Some(crate::joints::EventComparison::BisectRejections);
                let fraction = if control.error_scaled_retry {
                    fraction.min(0.9 / ratio.sqrt()).clamp(0.0625, 0.9375)
                } else if locate && fraction < 1. {
                    fraction.clamp(0.0625, 0.9375)
                } else {
                    0.5
                };
                (h * fraction).max(settings.minimum_increment.min(h * 0.5))
            } else {
                let desired = if ratio > 0. {
                    (0.9 * h / ratio.sqrt()).min(base)
                } else {
                    base
                };
                let end = start + h;
                let remaining = crate::joints::GlobalStepControl::next(end, base, base) - end;
                if control.error_scaled_retry && remaining > 0. {
                    remaining.min(desired)
                } else if remaining > 0. {
                    remaining / (remaining / desired).round().max(1.)
                } else {
                    desired
                }
                .max(settings.minimum_increment)
            };
            audit.proposed_increment = Some(next.min(base));
        }
        if control.localize_friction_events {
            let joints = self
                .joints
                .as_ref()
                .ok_or_else(|| Error::Input("missing JOINT model".into()))?;
            let resolution = (base / 64.).max(settings.minimum_increment);
            if let Some((offset, gp)) = joints.friction_event_fraction(
                [a, b, d],
                h,
                resolution,
                control
                    .resolve_slip_path
                    .then_some(settings.minimum_increment),
                control.one_sided_reclosure,
            ) {
                audit.friction_event_target = Some((start + offset, gp));
                audit.proposed_increment = Some(if audit.reject {
                    offset.min(audit.proposed_increment.unwrap_or(h * 0.5))
                } else {
                    offset
                });
                audit.reject = true;
            }
        }
        if let Some(observer) = self.observer
            && let Some(size) = observer.c01_arc_retry(crate::stage_control::ArcSample {
                stage: coarse.state.stage_index,
                start,
                end: start + h,
                base,
                old_u: &old.displacement_m,
                trial_u: &coarse.state.displacement_m,
                path_rejected: audit.reject,
            })
        {
            if audit.reject || !size.is_finite() || size <= 0. || size > base {
                return Err(Error::Control("invalid arc-length correction".into()));
            }
            audit.arc_correction = true;
            audit.reject = true;
            audit.proposed_increment = Some(size);
        }
        let trial = if control.resolve_slip_path && !audit.reject {
            fine
        } else {
            coarse
        };
        Ok((trial, Some(audit)))
    }
}

/// Predict a next trial size from the O(h^2) step-doubling estimate.
/// This affects proposals only; every proposed step is solved and checked again.
pub(super) fn next_increment(a: &PathErrorAudit, minimum: f64) -> f64 {
    if let Some(size) = a.proposed_increment {
        return size;
    }
    let ratio = (a.maximum_slip_error_m / a.slip_budget_m)
        .max(a.maximum_dissipation_error_kpa_m / a.dissipation_budget_kpa_m);
    // A fixed local error budget on a prescribed base interval: for a smooth
    // first-order path the coarse/fine difference is O(h^2).
    let factor = if ratio > 0. {
        (0.8 / ratio.sqrt()).clamp(0.5, 2.)
    } else {
        2.
    };
    (a.actual_increment * factor)
        .min(a.base_increment)
        .max(minimum)
}
