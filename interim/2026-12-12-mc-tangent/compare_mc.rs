//! In a private copy only, link the exact source of the earlier MC module
//! alongside the current implementation. No benchmark bypass in production.
use serde_json::json;
use sha2::{Digest, Sha256};
use soil_fem_3d::{elastic, mc, mc_original};
use std::hint::black_box;
use std::time::Instant;

type Outcome = std::result::Result<(Vec<u8>, [u64; 36]), String>;

fn response<T: serde::Serialize>(r: soil_fem_3d::Result<(T, elastic::Tensor)>) -> Outcome {
    r.map(|(u, d)| {
        (
            serde_json::to_vec(&u).unwrap(),
            std::array::from_fn(|k| d.as_slice()[k].to_bits()),
        )
    })
    .map_err(|e| e.to_string())
}

fn check(path: String) {
    let bytes = std::fs::read(&path).unwrap();
    let hash = format!("{:x}", Sha256::digest(&bytes));
    let value: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
    let states = &value["geostatic"]["last_committed"]["material_states"];
    let model = &value["ground"]["materials"][0]["mohr_coulomb"];
    let old: mc_original::Parameters = serde_json::from_value(model.clone()).unwrap();
    let new: mc::Parameters = serde_json::from_value(model.clone()).unwrap();
    let reference: Vec<mc_original::State> = serde_json::from_value(states.clone()).unwrap();
    let current: Vec<mc::State> = serde_json::from_value(states.clone()).unwrap();
    assert_eq!(reference.len(), current.len());
    assert_eq!(current.len(), 32400);
    drop(value);
    for mode in ["regular", "transition"] {
        let mut a = old.clone();
        let mut b = new.clone();
        let change = mode == "transition";
        if change {
            a.cohesion_kpa *= 0.995;
            b.cohesion_kpa *= 0.995;
        }
        let inputs = (0..current.len())
            .map(|i| {
                let increment =
                    std::array::from_fn(|k| (((i * 37 + k * 17) % 67) as f64 - 33.) * 2e-7);
                (
                    increment,
                    if i % 5 == 0 { 3 } else { 1 },
                    [1e-9, 1e-7, 1e-6][i % 3],
                )
            })
            .collect::<Vec<_>>();
        let left = |i: usize| {
            let (de, n, h) = inputs[i];
            if change {
                a.stress_tangent_transition_partition(&old, &reference[i], de, n, h)
            } else {
                a.stress_tangent_partition(&reference[i], de, n, h)
            }
        };
        let right = |i: usize| {
            let (de, n, h) = inputs[i];
            if change {
                b.stress_tangent_transition_partition(&new, &current[i], de, n, h)
            } else {
                b.stress_tangent_partition(&current[i], de, n, h)
            }
        };
        let mut failed = 0;
        let mut plastic = 0;
        let mut digest = Sha256::new();
        for i in 0..current.len() {
            let result = right(i);
            match &result {
                Ok((v, _)) if v.plastic_substeps > 0 => plastic += 1,
                Err(_) => failed += 1,
                _ => {}
            }
            let before = response(left(i));
            assert_eq!(before, response(result), "point {i}");
            digest.update(
                serde_json::to_vec(&before.as_ref().map(|(u, d)| (u, d.as_slice()))).unwrap(),
            );
        }
        let benchmark = |before: bool| {
            let t = Instant::now();
            for i in 0..current.len() {
                if before {
                    let _ = black_box(left(i));
                } else {
                    let _ = black_box(right(i));
                }
            }
            t.elapsed().as_secs_f64()
        };
        let mut before = vec![];
        let mut after = vec![];
        for repeat in 0..4 {
            if repeat % 2 == 0 {
                before.push(benchmark(true));
                after.push(benchmark(false));
            } else {
                after.push(benchmark(false));
                before.push(benchmark(true));
            }
        }
        println!(
            "{}",
            json!({"mode":mode,"input_sha256":hash,"points":current.len(),"errors":failed,"plastic":plastic,"all_updates_and_tangent_bits_equal":true,"outcomes_sha256":format!("{:x}",digest.finalize()),"before_seconds":before,"after_seconds":after})
        );
    }
}

fn main() {
    check(std::env::args().nth(1).unwrap());
}
