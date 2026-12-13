        // Observation only, never read by the contact or equilibrium solvers.
        if length > 0. {
            let old_limit = self.friction_coefficient * (-qold.dot(&n)).max(0.);
            let old_norm = tauold.norm();
            let start = tauold.dot(&plastic);
            let mean = 0.5 * (start + tau.dot(&plastic));
            let pressure = 0.5 * (limit - old_limit) * length;
            let margin = 0.5 * (old_limit - old_norm) * length;
            let turn = 0.5 * (old_norm * length - start);
            let defect = dissipation - (mean + pressure + margin + turn);
            let size = 1. + start.abs() + dissipation + (limit + old_limit) * length;
            assert!(defect.abs() <= 64. * f64::EPSILON * size);
            for (slot, increment) in s.local_work.iter_mut().zip([
                mean, pressure, margin, turn, defect, length, dissipation, 1.,
            ]) {
                *slot += increment;
            }
        }
