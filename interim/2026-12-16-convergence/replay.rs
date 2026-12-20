//! Replay a saved Tri6 or Q8 plane-strain path with the project's 3D material model.
use soil_fem_3d::mc::{Flow, Parameters, Return, State};
use std::io::{BufReader, Read};

fn rule() -> Vec<([f64; 3], f64)> {
    let mut points = Vec::new();
    match std::env::args().nth(1).as_deref() {
        None | Some("--substeps") | Some("--ordered") => {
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
        Some("--six") => {
            for (t, w) in [
                (0.445948490915965, 0.223381589678011),
                (0.091576213509771, 0.109951743655322),
            ] {
                for i in 0..3 {
                    let mut a = [t; 3];
                    a[i] = 1. - 2. * t;
                    points.push((a, w));
                }
            }
        }
        Some("--vertex") => {
            for i in 0..3 {
                let mut a = [0.; 3];
                a[i] = 1.;
                points.push((a, 1. / 12.));
            }
            points.push(([1. / 3.; 3], 3. / 4.));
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

fn quadrilateral(order: usize) -> Vec<([f64; 3], f64)> {
    let rule: Vec<(f64, f64)> = match order {
        2 => {
            let a = (1f64 / 3.).sqrt();
            vec![(-a, 1.), (a, 1.)]
        }
        3 => {
            let a = (3f64 / 5.).sqrt();
            vec![(-a, 5. / 9.), (0., 8. / 9.), (a, 5. / 9.)]
        }
        4 => {
            let a = ((3. + 2. * (6f64 / 5.).sqrt()) / 7.).sqrt();
            let b = ((3. - 2. * (6f64 / 5.).sqrt()) / 7.).sqrt();
            let u = (18. - 30f64.sqrt()) / 36.;
            vec![(-a, u), (-b, 1. - u), (b, 1. - u), (a, u)]
        }
        _ => panic!("unsupported Q8 rule"),
    };
    let mut result = Vec::new();
    for &(r, x) in &rule {
        for &(s, y) in &rule {
            result.push(([r, s, 0.], x * y));
        }
    }
    result
}

// Extend a bilinear corner basis by subtracting its values on adjacent
// edge nodes. This is independent of the expanded polynomials in Python.
fn serendipity(r: f64, s: f64) -> [[f64; 3]; 8] {
    let mut out = [[0.; 3]; 8];
    let a = 0.5 * (1. - r * r);
    let b = 0.5 * (1. - s * s);
    out[4] = [a * (1. - s), -r * (1. - s), -a];
    out[5] = [b * (1. + r), b, -s * (1. + r)];
    out[6] = [a * (1. + s), -r * (1. + s), a];
    out[7] = [b * (1. - r), -b, -s * (1. - r)];
    for (i, (x, y)) in [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
        .into_iter()
        .enumerate()
    {
        let n = [
            (1. + x * r) * (1. + y * s),
            x * (1. + y * s),
            y * (1. + x * r),
        ];
        for j in 0..3 {
            out[i][j] = 0.25 * n[j] - 0.5 * (out[4 + i][j] + out[4 + (i + 3) % 4][j]);
        }
    }
    out
}

fn main() {
    match std::env::args().nth(1) {
        Some(flag) if flag.starts_with("--q8-") => {
            run::<8>(quadrilateral(flag[5..].parse().unwrap()))
        }
        _ => run::<6>(rule()),
    }
}

fn read_vector(
    next: &mut impl FnMut() -> f64,
    nodes: &[[f64; 2]],
    weights: &[f64],
) -> Vec<[f64; 2]> {
    let n = nodes.len();
    let mut v = vec![[0.; 2]; n];
    let mut body = 0.;
    let mut size = 0_f64;
    for i in 0..n {
        let [x, z] = [next(), next()];
        if nodes[i][1] == 0. {
            assert!(x == 0. && z == 0.);
        }
        if nodes[i][0] == 0. {
            assert_eq!(x, 0.);
        }
        body += weights[i] * z;
        size = size.max(x.hypot(z));
        v[i] = [x, z];
    }
    assert!(body.abs() < 1e-17 && (size - 1e-8).abs() < 1e-20);
    v
}

fn run<const N: usize>(quadrature: Vec<([f64; 3], f64)>) {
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
    let partitioned = std::env::args().any(|flag| flag == "--substeps");
    let ordered = std::env::args().any(|flag| flag == "--ordered");
    let compare = std::env::args().any(|flag| flag == "--local-check");
    assert!(!ordered || (fixed > 0. && N == 6 && nq == 3));
    assert!(!compare || (ordered && !partitioned));
    let work = std::env::args().any(|flag| flag == "--work");
    assert!(!work || (ordered && !compare && !partitioned));
    let mut local = Vec::new();
    let mut work_ratios = Vec::new();
    assert!(!partitioned || fixed > 0.);
    let mut prior_factor = if fixed == 0. { 1. } else { fixed };
    let nodes: Vec<[f64; 2]> = (0..n).map(|_| [next(), next()]).collect();
    let cells: Vec<[usize; N]> = (0..ne)
        .map(|_| std::array::from_fn(|_| next() as usize))
        .collect();
    let mut weights = vec![0.; n];
    let mut deriv = Vec::new();
    for ids in &cells {
        let p = ids.map(|i| nodes[i]);
        if N == 8 {
            for i in 0..4 {
                for d in 0..2 {
                    assert!((2. * p[i + 4][d] - p[i][d] - p[(i + 1) % 4][d]).abs() < 1e-11);
                }
            }
            for &([r, s, _], weight) in &quadrature {
                let h = serendipity(r, s);
                let mut jac = [[0.; 2]; 2];
                for i in 0..8 {
                    for d in 0..2 {
                        for k in 0..2 {
                            jac[d][k] += p[i][d] * h[i][k + 1];
                        }
                    }
                }
                let [[a, b], [c, d]] = jac;
                let det = a * d - b * c;
                assert!(det > 0.);
                let mut g = [[0.; 2]; N];
                for i in 0..8 {
                    let [value, dr, ds] = h[i];
                    weights[ids[i]] += 20. * value * weight * det;
                    g[i] = [(d * dr - c * ds) / det, (a * ds - b * dr) / det];
                }
                deriv.push((g, weight * det));
            }
            continue;
        }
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
            let mut g = [[0.; 2]; N];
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
    // Prescribed virtual displacements are separate from the equilibrium path.
    // Their support displacements vanish, and body force does no net work.
    let mut probes_work = Vec::new();
    if work {
        for _ in 0..2 {
            probes_work.push(read_vector(&mut next, &nodes, &weights));
        }
    }
    let mut old = vec![[0.; 2]; n];
    let mut peak = 0_f64;
    let mut residuals = Vec::with_capacity(steps);
    let mut prior = 0.;
    let mut unbalanced = 0_f64;
    for _ in 0..steps {
        let progress = next();
        let steps = if partitioned {
            let value = next();
            assert!(value.fract() == 0. && (1.0..=64.0).contains(&value));
            value as usize
        } else {
            1
        };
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
        let previous_load = prior;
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
        // Independent probes start at the same pre-step state. Only the
        // original (one-part) state is committed for the next load.
        let mut probes = Vec::new();
        if compare {
            for (parts, fraction) in [(1, 0.5), (2, 1.), (4, 1.), (8, 1.)] {
                let p = previous_load + (progress - previous_load) * fraction;
                let initial: Vec<[f64; 2]> = weights.iter().map(|w| [0., w * p]).collect();
                probes.push((parts, fraction, initial, 0.0_f64));
            }
        }
        for (j, (g, w)) in deriv.iter().enumerate() {
            let ids = cells[j / nq];
            let mut de = [0.; 6];
            for (i, &node) in ids.iter().enumerate() {
                de[0] -= g[i][0] * du[node][0];
                de[2] -= g[i][1] * du[node][1];
                de[5] -= g[i][1] * du[node][0] + g[i][0] * du[node][1];
            }
            let accepted = if ordered {
                params.integrate_ordered_partition(&state[j], de, steps)
            } else if !transition {
                params.integrate_partition(&state[j], de, steps)
            } else {
                params.integrate_transition_partition(&from, &state[j], de, 1)
            }
            .expect("invalid material increment")
            .state;
            let s = accepted.effective_stress_compression_positive_kpa;
            for (n, fraction, forces, error) in &mut probes {
                let point = params
                    .integrate_ordered_partition(&state[j], de.map(|x| x * *fraction), *n)
                    .expect("invalid local material increment")
                    .state
                    .effective_stress_compression_positive_kpa;
                for (a, b) in s.iter().zip(point) {
                    *error = error.max((a - b).abs());
                }
                for (i, &node) in ids.iter().enumerate() {
                    forces[node][0] -= w * (g[i][0] * point[0] + g[i][1] * point[5]);
                    forces[node][1] -= w * (g[i][1] * point[2] + g[i][0] * point[5]);
                }
            }
            state[j] = accepted;
            for (i, &node) in ids.iter().enumerate() {
                residual[node][0] -= w * (g[i][0] * s[0] + g[i][1] * s[5]);
                residual[node][1] -= w * (g[i][1] * s[2] + g[i][0] * s[5]);
            }
        }
        let current = work.then(|| read_vector(&mut next, &nodes, &weights));
        for v in probes_work.iter().chain(current.iter()) {
            for scale in [0.1, 1., 10., -1.] {
                let (mut num, mut den) = (0., 0.);
                for (j, (g, w)) in deriv.iter().enumerate() {
                    let mut strain = [0.; 6];
                    for (a, &i) in cells[j / nq].iter().enumerate() {
                        strain[0] -= scale * g[a][0] * v[i][0];
                        strain[2] -= scale * g[a][1] * v[i][1];
                        strain[5] -= scale * (g[a][1] * v[i][0] + g[a][0] * v[i][1]);
                    }
                    let stress = params
                        .integrate_ordered_partition(&state[j], strain, 1)
                        .expect("invalid virtual increment")
                        .state
                        .effective_stress_compression_positive_kpa;
                    for i in [0, 2, 5] {
                        num += w
                            * strain[i]
                            * (stress[i] - state[j].effective_stress_compression_positive_kpa[i]);
                    }
                    let mu = params.young_kpa / (2. * (1. + params.poisson));
                    let lambda = 2. * mu * params.poisson / (1. - 2. * params.poisson);
                    den += w
                        * (lambda * (strain[0] + strain[2]).powi(2)
                            + 2. * mu * (strain[0].powi(2) + strain[2].powi(2))
                            + mu * strain[5].powi(2));
                }
                assert!(den > 0. && (num / den).is_finite());
                work_ratios.push(num / den);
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
        for (_, _, forces, error) in probes {
            let mut free = 0.;
            for (node, f) in nodes.iter().zip(forces) {
                if node[1] != 0. {
                    free += f[1].powi(2);
                    if node[0] != 0. {
                        free += f[0].powi(2);
                    }
                }
            }
            let gap = (free / scale).sqrt();
            assert!(gap.is_finite() && error.is_finite());
            local.push((gap, error));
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
    for value in work_ratios {
        println!("{value}");
    }
    for (gap, error) in local {
        println!("{gap} {error}");
    }
}
