//! Replay a saved Tri6 plane-strain path with the project's 3D material model.
use soil_fem_3d::mc::{Flow, Parameters, Return, State};
use std::io::{BufReader, Read};

fn rule() -> Vec<([f64; 3], f64)> {
    let mut points = Vec::new();
    match std::env::args().nth(1).as_deref() {
        None => {
            for i in 0..3 {
                let mut a = [1. / 6.; 3];
                a[i] = 2. / 3.;
                points.push((a, 1. / 3.));
            }
        }
        Some("--midpoints") => {
            for i in 0..3 {
                let mut a = [0.5; 3];
                a[i] = 0.;
                points.push((a, 1. / 3.));
            }
        }
        Some("--seven") => {
            points.push(([1. / 3.; 3], 0.225));
            for (r, s, w) in [
                (0.059715871789770, 0.470142064105115, 0.132394152788506),
                (0.797426985353087, 0.101286507323456, 0.125939180544827),
            ] {
                for i in 0..3 {
                    let mut a = [s; 3];
                    a[i] = r;
                    points.push((a, w));
                }
            }
        }
        _ => panic!("unknown integration rule"),
    }
    points
}

fn main() {
    let quadrature = rule();
    let nq = quadrature.len();
    let mut src = BufReader::new(std::io::stdin().lock());
    let mut next = || {
        let mut bytes = [0; 8];
        src.read_exact(&mut bytes).unwrap();
        let v = f64::from_le_bytes(bytes);
        assert!(v.is_finite());
        v
    };
    let n = next() as usize;
    let ne = next() as usize;
    let steps = next() as usize;
    // A zero header denotes one reduction factor per increment.
    let fixed = next();
    assert!(n <= 100000 && ne <= 50000 && steps <= 5000 && steps > 0 && fixed >= 0.);
    let mut prior_factor = if fixed == 0. { 1. } else { fixed };
    let nodes: Vec<[f64; 2]> = (0..n).map(|_| [next(), next()]).collect();
    let cells: Vec<[usize; 6]> = (0..ne)
        .map(|_| std::array::from_fn(|_| next() as usize))
        .collect();
    let mut weights = vec![0.; n];
    let mut deriv = Vec::new();
    for ids in &cells {
        let p = ids.map(|i| nodes[i]);
        let area = ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1])
            - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]))
            / 2.;
        assert!(area > 0.);
        let mut l = [[0.; 2]; 3];
        for i in 0..3 {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            for d in 0..2 {
                assert!((2. * p[i + 3][d] - p[i][d] - p[j][d]).abs() < 1e-12);
            }
            l[i] = [
                (p[j][1] - p[k][1]) / (2. * area),
                (p[k][0] - p[j][0]) / (2. * area),
            ];
            weights[ids[i + 3]] += area * 20. / 3.;
        }
        for &(a, w) in &quadrature {
            let mut g = [[0.; 2]; 6];
            for i in 0..3 {
                let j = (i + 1) % 3;
                for d in 0..2 {
                    g[i][d] = (4. * a[i] - 1.) * l[i][d];
                    g[i + 3][d] = 4. * (a[i] * l[j][d] + a[j] * l[i][d]);
                }
            }
            deriv.push((g, if nq == 3 { area / 3. } else { area * w }));
        }
    }
    assert!((weights.iter().sum::<f64>() - 4400.).abs() < 1e-8);
    let mut state = vec![
        State {
            effective_stress_compression_positive_kpa: [0.; 6],
            plastic_strain_compression_positive: [0.; 6],
            void_ratio: 0.6,
            equivalent_plastic_strain: 0.,
            plastic_work_kpa: 0.,
            last_return: Return::Elastic,
        };
        nq * ne
    ];
    let mut old = vec![[0.; 2]; n];
    let mut peak = 0_f64;
    let mut residuals = Vec::with_capacity(steps);
    let mut prior = 0.;
    let mut unbalanced = 0_f64;
    for _ in 0..steps {
        let progress = next();
        let f = if fixed == 0. { next() } else { fixed };
        assert!(
            (progress > prior && progress <= 1. && f == prior_factor)
                || (progress == 1. && prior == 1. && f > prior_factor)
        );
        let strength = |f: f64| Parameters {
            young_kpa: 100000.,
            poisson: 0.3,
            cohesion_kpa: 10. / f,
            friction_deg: ((20_f64.to_radians()).tan() / f).atan().to_degrees(),
            dilation_deg: 0.,
            tension_cutoff_kpa: None,
            flow: Flow::NonAssociated,
        };
        let params = strength(f);
        let from = strength(prior_factor);
        let transition = f != prior_factor;
        prior_factor = f;
        prior = progress;
        let mut du = vec![[0.; 2]; n];
        for i in 0..n {
            for d in 0..2 {
                let u = next();
                if nodes[i][1] == 0. || (nodes[i][0] == 0. && d == 0) {
                    assert_eq!(u, 0.);
                }
                du[i][d] = u - old[i][d];
                old[i][d] = u;
            }
        }
        let mut residual: Vec<[f64; 2]> = weights.iter().map(|w| [0., w * progress]).collect();
        for (j, (g, w)) in deriv.iter().enumerate() {
            let ids = cells[j / nq];
            let mut de = [0.; 6];
            for (i, &node) in ids.iter().enumerate() {
                de[0] -= g[i][0] * du[node][0];
                de[2] -= g[i][1] * du[node][1];
                de[5] -= g[i][1] * du[node][0] + g[i][0] * du[node][1];
            }
            state[j] = if !transition {
                params.integrate_partition(&state[j], de, 1)
            } else {
                params.integrate_transition_partition(&from, &state[j], de, 1)
            }
            .expect("invalid material increment")
            .state;
            let s = state[j].effective_stress_compression_positive_kpa;
            for (i, &node) in ids.iter().enumerate() {
                residual[node][0] -= w * (g[i][0] * s[0] + g[i][1] * s[5]);
                residual[node][1] -= w * (g[i][1] * s[2] + g[i][0] * s[5]);
            }
        }
        let mut sq = 0.;
        let mut scale = 0.;
        let mut reaction = [0.; 2];
        for i in 0..n {
            for d in 0..2 {
                if nodes[i][1] == 0. || (nodes[i][0] == 0. && d == 0) {
                    reaction[d] += residual[i][d];
                } else {
                    sq += residual[i][d].powi(2);
                    if d == 1 {
                        scale += weights[i].powi(2);
                    }
                }
            }
        }
        let ratio = (sq / scale).sqrt();
        assert!(ratio.is_finite());
        peak = peak.max(ratio);
        residuals.push(ratio);
        unbalanced = unbalanced.max(reaction[0].hypot(reaction[1] - 4400. * progress));
    }
    let mut diff = 0_f64;
    for v in &state {
        for i in [0, 2, 5, 1] {
            diff = diff.max((next() - v.effective_stress_compression_positive_kpa[i]).abs());
        }
    }
    assert_eq!(src.read(&mut [0; 1]).unwrap(), 0);
    println!("{} {} {} {} {}", steps, prior, peak, unbalanced, diff);
    for value in residuals {
        println!("{value}");
    }
}
