//! Signed Bernstein moments of the positive part of a quartic on a triangle.
//! All arithmetic is integer. Compile with -C overflow-checks=yes.
#![forbid(unsafe_code)]
use std::io::{self, BufRead};
type V = [i128; 15];
const SCALE: i128 = 1 << 90;
const ONE: i128 = 1 << 28;
const ALPHA: [[usize; 3]; 15] = [
    [0, 0, 4],
    [0, 1, 3],
    [0, 2, 2],
    [0, 3, 1],
    [0, 4, 0],
    [1, 0, 3],
    [1, 1, 2],
    [1, 2, 1],
    [1, 3, 0],
    [2, 0, 2],
    [2, 1, 1],
    [2, 2, 0],
    [3, 0, 1],
    [3, 1, 0],
    [4, 0, 0],
];
const FACT: [i128; 9] = [1, 1, 2, 6, 24, 120, 720, 5040, 40320];
const MASS_DEN: i128 = 1814400; // 10! / 2
const CORNERS: [usize; 3] = [14, 4, 0];
fn index(p: [usize; 3]) -> usize {
    [0, 5, 9, 12, 14][p[0]] + p[1]
}

struct Rules {
    mass: [V; 15],
    // Integer subtriangle restriction (denominator 16), sparse rows.
    children: [Vec<(usize, usize, i128)>; 4],
}

fn rules() -> Rules {
    let mut mass = [[0; 15]; 15];
    for (i, a) in ALPHA.iter().enumerate() {
        for (j, b) in ALPHA.iter().enumerate() {
            let mut weight = 24 * 24;
            for k in 0..3 {
                weight *= FACT[a[k] + b[k]] / (FACT[a[k]] * FACT[b[k]]);
            }
            mass[i][j] = weight;
        }
        assert_eq!(mass[i].iter().sum::<i128>(), MASS_DEN / 15);
    }
    let children = [
        [[0, 0], [0, 1], [0, 2]],
        [[0, 1], [1, 1], [1, 2]],
        [[0, 2], [1, 2], [2, 2]],
        [[0, 1], [1, 2], [0, 2]],
    ]
    .map(|tri| {
        let mut entries = Vec::new();
        for (i, a) in ALPHA.iter().enumerate() {
            let mut row = [0; 15];
            for mask in 0..16 {
                let mut p = [0; 3];
                let mut k = 0;
                for j in 0..3 {
                    for _ in 0..a[j] {
                        p[tri[j][(mask >> k) & 1]] += 1;
                        k += 1;
                    }
                }
                row[index(p)] += 1;
            }
            for (j, w) in row.into_iter().enumerate() {
                if w > 0 {
                    entries.push((i, j, w));
                }
            }
        }
        entries
    });
    Rules { mass, children }
}

fn full(c: &V, r: &Rules) -> V {
    let mut out = [0; 15];
    for (m, v) in r.mass.iter().zip(&mut out) {
        *v = m.iter().zip(c).map(|(w, x)| w * x).sum::<i128>() / MASS_DEN;
    }
    out
}

fn mul(x: i128, t: i128) -> i128 {
    (x * t) >> 28
}

// Restrict a quartic to the subtriangle with vertex b moved towards a.
// The transpose maps moments back to the original test functions.
fn move_edge(x: &mut V, a: usize, b: usize, t: i128, transpose: bool) {
    for k in 0..4 {
        let n = 4 - k;
        let mut ix = [0; 5];
        for (j, slot) in ix.iter_mut().enumerate().take(n + 1) {
            let mut p = [0; 3];
            p[3 - a - b] = k;
            p[b] = j;
            p[a] = n - j;
            *slot = index(p);
        }
        if transpose {
            for level in (1..=n).rev() {
                for j in level..=n {
                    let v = x[ix[j]];
                    let w = mul(v, t);
                    x[ix[j - 1]] += v - w;
                    x[ix[j]] = w;
                }
            }
        } else {
            for level in 1..=n {
                for j in (level..=n).rev() {
                    let v = x[ix[j - 1]];
                    x[ix[j]] = v + mul(x[ix[j]] - v, t);
                }
            }
        }
    }
}

// Compute the integral of the signed polynomial on an approximate positive
// set. A uniform perturbation of the interpolating plane encloses any point
// where the sign decision differs, including rounding of the two cuts.
fn clipped(c: &V, r: &Rules) -> (V, i128) {
    let h = CORNERS.map(|i| c[i]);
    let lo = *h.iter().min().unwrap();
    let hi = *h.iter().max().unwrap();
    let span = hi - lo;
    let mut error = 0;
    for (a, v) in ALPHA.iter().zip(c) {
        let plane = a.iter().zip(h).map(|(n, w)| *n as i128 * w).sum::<i128>();
        error = error.max((4 * v - plane).abs());
    }
    let band = (error + 3) / 4 + (span + ONE - 1) / ONE;
    let fraction = if span == 0 {
        ONE
    } else {
        ONE.min((4 * band * ONE + span - 1) / span)
    };
    let bound = (band * fraction + ONE - 1) / ONE + 256;
    if lo >= 0 {
        return (full(c, r), bound);
    }
    if hi <= 0 {
        return ([0; 15], bound);
    }
    let keep = h.iter().filter(|v| **v > 0).count() == 1;
    let a = h.iter().position(|v| (*v > 0) == keep).unwrap();
    let b = (a + 1) % 3;
    let d = (a + 2) % 3;
    let cut = |j: usize| h[a].abs() * ONE / (h[a] - h[j]).abs();
    let (u, v) = (cut(b), cut(d));
    let mut sub = *c;
    move_edge(&mut sub, a, b, u, false);
    move_edge(&mut sub, a, d, v, false);
    let mut m = full(&sub, r);
    move_edge(&mut m, a, d, v, true);
    move_edge(&mut m, a, b, u, true);
    for x in &mut m {
        *x = mul(mul(*x, u), v);
    }
    if !keep {
        for (x, f) in m.iter_mut().zip(full(c, r)) {
            *x = f - *x;
        }
    }
    (m, bound)
}

// Each error bounds the l1 norm over all 15 moments. Every restriction is
// row-stochastic, so its transpose cannot amplify this norm.
fn integrate(c: &V, r: &Rules, depth: u32, visits: &mut u64) -> (V, i128) {
    *visits += 1;
    if c.iter().all(|x| *x <= 0) {
        return ([0; 15], 0);
    }
    if c.iter().all(|x| *x >= 0) {
        return (full(c, r), 15);
    }
    if depth == 0 {
        return clipped(c, r);
    }
    let mut result = [0; 15];
    let mut bound = 0;
    for op in &r.children {
        let mut p = [0; 15];
        for &(i, j, w) in op {
            p[i] += c[j] * w;
        }
        for x in &mut p {
            *x >>= 4;
        }
        let (value, err) = integrate(&p, r, depth - 1, visits);
        bound += err + 1;
        for &(i, j, w) in op {
            result[j] += value[i] * w;
        }
    }
    for x in &mut result {
        *x >>= 6;
    }
    (result, (bound + 3) / 4 + 15)
}

fn main() {
    let r = rules();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut row = line.split_whitespace();
        let depth: u32 = row.next().unwrap().parse().unwrap();
        assert!(depth <= 15);
        let mut c = [0; 15];
        for x in &mut c {
            *x = row.next().unwrap().parse().unwrap();
            assert!((-SCALE..=SCALE).contains(x));
        }
        assert!(row.next().is_none());
        let mut visits = 0;
        let (m, error) = integrate(&c, &r, depth, &mut visits);
        print!("{visits} {}", error + 1); // root coefficients truncated once
        for v in m {
            print!(" {v}");
        }
        println!();
    }
}
