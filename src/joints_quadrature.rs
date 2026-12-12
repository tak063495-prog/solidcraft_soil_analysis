//! Mechanical trace only. Every point has its own committed contact history.

use crate::{
    Error, Result,
    elements::{self, FacePoint},
};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum ContactQuadrature {
    /// One collapsed product rule in the local order of face A.
    Duffy { order: usize },
    /// Equal-weight union of the three choices of distinguished vertex.
    Symmetric { order: usize },
}

pub(super) fn face_points(
    nodes: &[[f64; 3]],
    rule: Option<ContactQuadrature>,
) -> Result<Vec<FacePoint>> {
    let Some(rule) = rule else {
        return elements::face_points(nodes);
    };
    let order = match rule {
        ContactQuadrature::Duffy { order } | ContactQuadrature::Symmetric { order } => order,
    };
    if nodes.len() != 6 || !(4..=24).contains(&order) {
        return Err(Error::Input(
            "JOINT contact_quadrature requires Tri6 and order from 4 through 24".into(),
        ));
    }
    if matches!(rule, ContactQuadrature::Duffy { .. }) {
        return elements::face_points_order(nodes, order);
    }

    // Start from the same physical corner after a cyclic relabeling.
    // Cycles preserve the outward normal. Edge ij follows vertex i.
    let mut start = 0;
    for i in 1..3 {
        if nodes[i] < nodes[start] {
            start = i;
        }
    }
    let mut points = Vec::with_capacity(3 * order * order);
    for offset in [start, (start + 1) % 3, (start + 2) % 3] {
        let mut local = [0, 1, 2, 3, 4, 5];
        local[..3].rotate_left(offset);
        local[3..].rotate_left(offset);
        for mut q in elements::face_points_order(&local.map(|i| nodes[i]), order)? {
            q.shape[..3].rotate_right(offset);
            q.shape[3..].rotate_right(offset);
            q.area_vector = q.area_vector.map(|v| v / 3.);
            points.push(q);
        }
    }
    Ok(points)
}
