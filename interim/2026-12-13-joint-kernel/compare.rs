//! Paired material-point experiment. Both implementations compile as local
//! modules of this example with the same toolchain and optimization flags.
use serde_json::json;
use sha2::{Digest, Sha256};
use soil_fem_3d::{Error, Result};
use std::hint::black_box;
use std::time::Instant;
#[allow(dead_code)]
#[path = "../src/joint_law.rs"]
mod candidate;
#[allow(dead_code)]
#[path = "previous/joint_law.rs"]
mod previous;

const AXIS: [f64; 3] = [0., 0., 1.];
const TARGETS: [[f64; 3]; 12] = [
    [0., 0., -1e-4],
    [1e-5, -2e-5, -1e-4],
    [8e-4, -2e-4, -1.4e-4],
    [9e-4, 1e-4, -1e-5],
    [1e-3, 3e-4, 0.],
    [1.2e-3, 5e-4, 2e-4],
    [1.3e-3, 6e-4, 4e-4],
    [-1e-4, 4e-4, 1e-5],
    [0., 0., 0.],
    [-6e-4, 4e-4, -8e-5],
    [4e-4, -1e-4, -2e-4],
    [0.; 3],
];

fn bits(data: &[f64]) -> Vec<u64> {
    assert!(data.iter().all(|x| x.is_finite()));
    data.iter().map(|v| v.to_bits()).collect()
}

fn verify() -> Result<serde_json::Value> {
    let mut digest = Sha256::new();
    let mut states = [0_u64; 3];
    let mut transitions = [[0_u64; 3]; 3];
    let mut counter = 0;
    let mut seed = 71453_u64;
    for mu in [0., 0.3, 0.8] {
        for normal in [AXIS, [0.6, 0., 0.8], [0.36, 0.48, 0.8], [-0.8, 0.6, 0.]] {
            for generation in 0..3 {
                let a = previous::Material {
                    normal_stiffness_kpa_m: 1e6,
                    tangential_stiffness_kpa_m: 2e5,
                    friction_coefficient: mu,
                };
                let b: candidate::Material = serde_json::from_value(serde_json::to_value(&a)?)?;
                let jump = [1e-4, -3e-5, 1.5e-5];
                let q = if generation == 2 && normal == AXIS && mu > 0. {
                    [5., -4., -50.]
                } else {
                    [0.; 3]
                };
                let mut x = if generation == 0 {
                    previous::PointState::initial(normal)?
                } else {
                    a.birth(normal, jump, q)?
                };
                let mut y = if generation == 0 {
                    candidate::PointState::initial(normal)?
                } else {
                    b.birth(normal, jump, q)?
                };
                assert_eq!(serde_json::to_vec(&x)?, serde_json::to_vec(&y)?);
                let mut before = 1;
                for i in 0..800 {
                    let mut target = TARGETS[i % TARGETS.len()];
                    if i % 24 >= 12 {
                        for v in &mut target {
                            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                            *v += ((seed >> 11) as f64 / 9007199254740992. - 0.5) * 8e-4;
                        }
                    }
                    if i % 61 == 60 {
                        target = x.jump_m;
                    }
                    let k = if i == 799 && normal == AXIS && generation == 0 {
                        50000
                    } else {
                        [1, 2, 4, 8, 13, 32, 64][i % 7]
                    };
                    let left = a.integrate_partition(&x, target, k)?;
                    let right = b.integrate_partition(&y, target, k)?;
                    let saved = serde_json::to_vec(&left)?;
                    assert_eq!(saved, serde_json::to_vec(&right)?);
                    let ja = a.semismooth_tangent(&x, target, k)?;
                    let jb = b.semismooth_tangent(&y, target, k)?;
                    assert_eq!(bits(ja.as_slice()), bits(jb.as_slice()));
                    let da = a.tangent(&x, target, k, 1e-8)?;
                    let db = b.tangent(&y, target, k, 1e-8)?;
                    assert_eq!(bits(da.as_slice()), bits(db.as_slice()));
                    digest.update(saved);
                    for v in ja.iter().chain(da.iter()) {
                        digest.update(v.to_le_bytes());
                    }
                    let current = match left.status {
                        previous::Status::Open => 0,
                        previous::Status::Stick => 1,
                        previous::Status::Slip => 2,
                    };
                    states[current] += 1;
                    if i > 0 {
                        transitions[before][current] += 1;
                    }
                    before = current;
                    x = left;
                    y = right;
                    counter += 1;
                }
                let original = serde_json::to_vec(&y)?;
                for k in [0, 50001] {
                    assert!(a.integrate_partition(&x, [0.; 3], k).is_err());
                    assert!(b.integrate_partition(&y, [0.; 3], k).is_err());
                    assert!(b.semismooth_tangent(&y, [0., 0., 1.], k).is_err());
                }
                assert!(
                    b.integrate_partition(&y, [1e200, -1e200, -1e200], 8)
                        .is_err()
                );
                assert_eq!(original, serde_json::to_vec(&y)?);
            }
        }
    }
    assert!(transitions.iter().flatten().all(|n| *n > 0));
    Ok(
        json!({"trials":counter,"states":states,"transitions":transitions,"digest":format!("{:x}",digest.finalize())}),
    )
}

macro_rules! benchmark {
    ($name:ident,$which:ident) => {
        #[inline(never)]
        fn $name(k: usize, iterations: usize, mode: u8) -> Result<(u128, u64)> {
            let law = $which::Material {
                normal_stiffness_kpa_m: 1e6,
                tangential_stiffness_kpa_m: 2e5,
                friction_coefficient: 0.3,
            };
            let mut x = $which::PointState::initial(AXIS)?;
            let mut check = 0u64;
            let start = Instant::now();
            for i in 0..iterations {
                let mut target = TARGETS[i % TARGETS.len()];
                if mode == 1 {
                    target[2] = -target[2].abs() - 1e-4;
                }
                if mode == 2 {
                    target[2] = target[2].abs() + 1e-4;
                }
                let t = black_box(target);
                let j = law.semismooth_tangent(black_box(&x), t, k)?;
                check = check.rotate_left(1) ^ black_box(j)[(0, 0)].to_bits();
                x = black_box(law.integrate_partition(black_box(&x), t, k)?);
                check = check.rotate_left(1) ^ x.endpoint_work_kpa_m.to_bits();
            }
            Ok((start.elapsed().as_nanos(), check))
        }
    };
}
benchmark!(old, previous);
benchmark!(new, candidate);

fn main() -> Result<()> {
    let checked = verify()?;
    let mut timings = vec![];
    for (mode, name) in ["cycle", "closed", "open"].into_iter().enumerate() {
        for k in [1, 8, 32] {
            let n = if k == 1 { 120000 } else { 24000 };
            old(k, 1200, mode as u8)?;
            new(k, 1200, mode as u8)?;
            let mut samples = vec![];
            for index in 0..8 {
                let (a, b) = if index % 2 == 0 {
                    (old(k, n, mode as u8)?, new(k, n, mode as u8)?)
                } else {
                    let second = new(k, n, mode as u8)?;
                    (old(k, n, mode as u8)?, second)
                };
                assert_eq!(a.1, b.1);
                samples.push([a.0, b.0]);
            }
            timings.push(json!({"path":name,"count":k,"iterations":n,"paired_ns":samples}));
        }
    }
    println!("{}", json!({"checked":checked,"timings":timings}));
    Ok(())
}
