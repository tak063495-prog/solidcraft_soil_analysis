// P4 Bernstein restriction and product integrals are shared with first_slip.
// Keep the accumulated slip on each cell, in units of 2^-70 m.
fn inside([x, y, p]: &Input) -> bool {
    (0..15).all(|i| 4 * (x[i] * x[i] + y[i] * y[i]) <= 9 * p[i] * p[i])
}

// Bound a nonlinear update between the 15 control vectors and their
// convex combinations. Return None if subdivision is needed.
fn update(s: &mut Slip, [x, y, p]: &Input, refine: bool) -> Option<i128> {
    let u: V = std::array::from_fn(|i| x[i] - s[0][i]);
    let v: V = std::array::from_fn(|i| y[i] - s[1][i]);
    let norm2: V = std::array::from_fn(|i| u[i] * u[i] + v[i] * v[i]);
    if (0..15).all(|i| 4 * norm2[i] <= 9 * p[i] * p[i]) {
        return Some(0);
    }
    let mixed = (0..15).any(|i| 4 * norm2[i] < 9 * p[i] * p[i]);
    if mixed && refine {
        return None;
    }
    let a = u.iter().sum::<i128>() / 15;
    let b = v.iter().sum::<i128>() / 15;
    let d = (a * a + b * b).isqrt();
    if d == 0 {
        return None;
    }
    let mut lo = i128::MAX;
    let mut transverse = 0;
    let mut nlo = i128::MAX;
    let mut nhi = 0;
    let mut min_h = i128::MAX;
    let mut max_h = 0;
    for i in 0..15 {
        let dot = a * u[i] + b * v[i];
        if dot <= d {
            return None;
        }
        lo = lo.min(dot / (d + 1));
        transverse = transverse.max(up((a * v[i] - b * u[i]).abs(), d));
        let n = norm2[i].isqrt();
        nlo = nlo.min(n);
        nhi = nhi.max(n + 1);
        let h = n - 3 * p[i] / 2;
        min_h = min_h.min(h - 1);
        max_h = max_h.max(h + 1);
        // Truncate a control-point radial increment. The length error
        // is <1, normalization adds <=1 and final truncation adds <sqrt(2).
        if h > 0 {
            s[0][i] += h * u[i] / n;
            s[1][i] += h * v[i] / n;
        }
    }
    // A = mean(norm), N = norm(mean). A-N <= V^2/(2L).
    // Activating before averaging costs at most the smaller of the
    // maximum positive and maximum negative scalar margins.
    let bend = up(transverse * transverse, 2 * lo);
    let kink = if mixed { max_h.min((-min_h).max(0)) } else { 0 };
    // Subtract c times the radii n_i, c=mean(h+)/A. The mean of the
    // remaining coefficients vanishes. Variation of unit direction is
    // bounded by 2V/L; the c term costs at most A-N once more.
    // Project along any unit vector. Cauchy-Schwarz bounds the
    // covariance by the product of the two ranges divided by four.
    let span = max_h - min_h.max(0) + up(max_h * (nhi - nlo), nlo);
    Some(2 * bend + kink + up(span * transverse, 2 * lo) + 4)
}

fn leaf(history: &[Input], r: &Rules, refine: bool) -> Option<(Slip, i128)> {
    let mut slip = [[0; 15]; 2];
    let mut error = 0;
    for c in history {
        // Projection on the closed disk is nonexpansive in old slip.
        error += update(&mut slip, c, refine)?;
    }
    Some((slip.map(|v| full(&v, r)), error + 30))
}

fn integrate(
    history: &[Input],
    r: &Rules,
    level: u32,
    base: u32,
    last: u32,
    visits: &mut u64,
) -> (Slip, i128) {
    *visits += 1;
    // A leading all-stick prefix needs no history inside this subtree.
    let Some(start) = history.iter().position(|c| !inside(c)) else {
        return ([[0; 15]; 2], 0);
    };
    let tail = &history[start..];
    if level >= base {
        if let Some(answer) = leaf(tail, r, level < last) {
            return answer;
        }
    }
    assert!(level < last, "no common projection axis on leaf");
    let mut child = vec![[[0; 15]; 3]; tail.len()];
    let mut total = [[0; 15]; 2];
    let mut bound = 0;
    for op in &r.children {
        for (dst, src) in child.iter_mut().zip(tail) {
            *dst = src.map(|v| restrict(v, op));
        }
        let (m, e) = integrate(&child, r, level + 1, base, last, visits);
        // Each restriction perturbs t_x,t_y,p by <1. The return map
        // is nonexpansive in t and 1-Lipschitz in the yield radius.
        bound += e + 3 * tail.len() as i128;
        for (dst, src) in total.iter_mut().zip(m) {
            for &(i, j, w) in op {
                dst[j] += w * src[i];
            }
        }
    }
    for v in total.iter_mut().flatten() {
        *v >>= 6;
    }
    (total, up(bound, 4) + 30)
}

fn main() {
    let r = rules();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut fields = line.split_whitespace();
        let base: u32 = fields.next().unwrap().parse().unwrap();
        let last: u32 = fields.next().unwrap().parse().unwrap();
        let count: usize = fields.next().unwrap().parse().unwrap();
        assert!(base <= last && last <= 20 && (1..=32).contains(&count));
        let mut path: Vec<Input> = vec![[[0; 15]; 3]; count];
        for block in &mut path {
            for v in block.iter_mut().flatten() {
                *v = fields.next().unwrap().parse().unwrap();
                assert!(v.abs() <= 1 << 60);
            }
            assert!(block[2].iter().all(|v| *v >= 0));
        }
        assert!(fields.next().is_none());
        let mut visits = 0;
        let (out, error) = integrate(&path, &r, 0, base, last, &mut visits);
        print!("{visits} {}", error + 3 * count as i128);
        for v in out.iter().flatten() {
            print!(" {v}");
        }
        println!();
    }
}
