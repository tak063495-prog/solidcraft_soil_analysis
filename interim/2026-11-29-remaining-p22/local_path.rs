//! Offline material-only replay on the native jump partition. stdin and stdout are JSONL.
use nalgebra::Vector3;
use serde::Deserialize;
use soil_fem_3d::joint_law::{Material, PointState};
use std::io::{self, BufRead};

#[derive(Deserialize)]
struct Request {
    material: Material,
    parent: PointState,
    target: [f64; 3],
    maximum_increment: f64,
    minimum_count: usize,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for line in io::stdin().lock().lines() {
        let r: Request = serde_json::from_str(&line?)?;
        let count = r.material.partition(&r.parent, r.target, r.maximum_increment)?.max(r.minimum_count);
        let start = Vector3::from(r.parent.jump_m);
        let delta = Vector3::from(r.target) - start;
        let mut states = vec![r.parent.clone()];
        for i in 1..=count {
            let jump = if i == count { r.target } else { (start + delta * (i as f64 / count as f64)).into() };
            let next = r.material.integrate_partition(states.last().unwrap(), jump, 1)?;
            states.push(next);
        }
        let check = r.material.integrate_partition(&r.parent, r.target, count)?;
        assert_eq!(serde_json::to_value(&check)?, serde_json::to_value(states.last())?);
        println!("{}", serde_json::to_string(&states)?);
    }
    Ok(())
}
