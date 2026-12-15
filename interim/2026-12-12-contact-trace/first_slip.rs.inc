// Appended to the P4 basis, restriction and product moments of normal_partial.rs.
// Sum of Euclidean errors over the 15 vector moments. Units are 2^-70 m.
type Slip = [V; 2];
type Input = [V; 3];

fn up(x: i128, d: i128) -> i128 {
    assert!(x >= 0 && d > 0);
    (x + d - 1) / d
}

fn restrict(v: V, op: &[(usize, usize, i128)]) -> V {
    let mut sub = [0; 15];
    for &(i, j, w) in op {
        sub[i] += v[j] * w;
    }
    sub.map(|s| s >> 4)
}

// Bernstein test functions are nonnegative. The positive part of a
// signed moment is a lower bound on the moment of the positive part.
// Replacing negative control coefficients by zero gives an upper bound.
fn positive(c: &V, r: &Rules, remaining: u32) -> (V, i128) {
    if c.iter().all(|v| *v <= 0) {
        return ([0; 15], 0);
    }
    if c.iter().all(|v| *v >= 0) {
        return (full(c, r), 15);
    }
    if remaining == 0 {
        let lo = full(c, r).map(|v| v.max(0));
        let hi = full(&c.map(|v| v.max(0)), r).map(|v| v + 1);
        let mut m = [0; 15];
        let mut err = 0;
        for i in 0..15 {
            assert!(lo[i] <= hi[i]);
            m[i] = (lo[i] + hi[i]) / 2;
            err += hi[i] - m[i];
        }
        return (m, err);
    }
    let mut total = [0; 15];
    let mut bound = 0;
    for op in &r.children {
        let (m, e) = positive(&restrict(*c, op), r, remaining - 1);
        bound += e + 1;
        for &(i, j, w) in op {
            total[j] += w * m[i];
        }
    }
    (total.map(|v| v >> 6), up(bound, 4) + 15)
}

// The center direction (a,b)/d has norm in [1,1+1/d). Project the
// displacement polynomial onto it, then integrate the positive part.
fn patch([x, y, p]: &Input, r: &Rules) -> (Slip, i128) {
    let (a, b) = (x[0], y[0]);
    let d = (a * a + b * b).isqrt();
    assert!(d > 0);
    let mut c = [0; 15];
    let mut lo = i128::MAX;
    let mut hi = 0;
    let mut transverse = 0;
    for i in 0..15 {
        let dot = a * x[i] + b * y[i];
        assert!(dot > 0);
        lo = lo.min(dot / (d + 1));
        hi = hi.max(up(dot, d));
        transverse = transverse.max(up((a * y[i] - b * x[i]).abs(), d));
        c[i] = dot / d - 3 * p[i] / 2;
    }
    assert!(lo > 0);
    let peak = (*c.iter().max().unwrap()).max(0);

    // Let u be the true unit direction of (a,b). The exact longitudinal
    // projection is >= lo. Norm minus projection is <= transverse^2/(2 lo).
    // The rounded scalar margin includes two divisions and a direction
    // normalization error <= hi/(d+1). Positive part is 1-Lipschitz.
    let scalar = 2 + up(hi, d + 1) + up(transverse * transverse, 2 * lo);
    // Unit direction chord <= tan(angle) <= transverse/lo.
    let rotation = up(peak * transverse, lo) + up(peak, d);
    let (m, err) = positive(&c, r, 4);
    let values = [a, b].map(|z| m.map(|v| z * v / d));
    (values, scalar + rotation + 2 * err + 30)
}

fn project(c: &Input, r: &Rules, depth: u32, visits: &mut u64) -> (Slip, i128) {
    *visits += 1;
    let [x, y, p] = c;
    // A convex combination of control points in the cone stays inside.
    if (0..15).all(|i| 4 * (x[i] * x[i] + y[i] * y[i]) <= 9 * p[i] * p[i]) {
        return ([[0; 15]; 2], 0);
    }
    if depth == 0 {
        return patch(c, r);
    }
    let mut result = [[0; 15]; 2];
    let mut budget = 0;
    for op in &r.children {
        let child = c.map(|v| restrict(v, op));
        let (m, err) = project(&child, r, depth - 1, visits);
        // Slip for a fixed radius is I minus projection onto a disk,
        // nonexpansive in t and 1-Lipschitz in the radius. Each child
        // restriction truncates x,y,p by <1: sqrt(2)+3/2 <3.
        budget += err + 3;
        for (dst, src) in result.iter_mut().zip(m) {
            for &(i, j, w) in op {
                dst[j] += src[i] * w;
            }
        }
    }
    // Child area 1/4, restriction denominator 16, stochastic rows.
    for x in result.iter_mut().flatten() {
        *x >>= 6;
    }
    (result, up(budget, 4) + 30)
}

fn main() {
    let r = rules();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut row = line.split_whitespace();
        let depth: u32 = row.next().unwrap().parse().unwrap();
        assert!(depth <= 15);
        let mut c: Input = [[0; 15]; 3];
        for x in c.iter_mut().flatten() {
            *x = row.next().unwrap().parse().unwrap();
            assert!(x.abs() <= 1 << 60);
        }
        assert!(row.next().is_none() && c[2].iter().all(|x| *x >= 0));
        let mut visits = 0;
        let (moments, err) = project(&c, &r, depth, &mut visits);
        print!("{visits} {}", err + 3);
        for v in moments.iter().flatten() {
            print!(" {v}");
        }
        println!();
    }
}
