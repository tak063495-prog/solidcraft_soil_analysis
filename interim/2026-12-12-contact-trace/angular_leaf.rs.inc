// A degree-four Bernstein weight is the probability of a histogram
// of four categorical draws. One changed draw moves along one edge.
const EDGES: [(usize, usize); 30] = {
    let mut edges = [(0, 0); 30];
    let mut k = 0;
    let mut i = 0;
    while i < 15 {
        let mut j = 0;
        while j < i {
            if ALPHA[i][0].abs_diff(ALPHA[j][0])
                + ALPHA[i][1].abs_diff(ALPHA[j][1])
                + ALPHA[i][2].abs_diff(ALPHA[j][2])
                == 2
            {
                edges[k] = (i, j);
                k += 1;
            }
            j += 1;
        }
        i += 1;
    }
    assert!(k == 30);
    edges
};

fn edge_width(a: &V) -> i128 {
    EDGES
        .iter()
        .map(|&(i, j)| (a[i] - a[j]).abs())
        .max()
        .unwrap()
}

// Bound the part of an interpolation defect parallel to the trial
// direction surviving one further projection. Do not assume sliding.
fn carry(radial: i128, lo: i128, u: &V, v: &V, [x, y, p]: &Input, next: Option<&Input>) -> i128 {
    let Some([nx, ny, np]) = next else {
        return radial;
    };
    let r = lo.min(3 * p.iter().min().unwrap() / 2) - radial;
    if 2 * r <= 3 * np.iter().max().unwrap() {
        return radial;
    }
    let mut span = 0;
    for i in 0..15 {
        let dx = nx[i] - x[i];
        let dy = ny[i] - y[i];
        if dx < 0 || dy < 0 || u[i] < 0 || v[i] < 0 {
            return radial;
        }
        span = span.max(dx.abs() + dy.abs());
    }
    // Along the radial segment the next trial vector is b e + dt,
    // b >= r and e.dt >= 0. Its angle with e has sine <= |dt|/r.
    up(span * radial, r).min(radial)
}

fn angular(s: &mut Slip, c: &Input, next: Option<&Input>, remaining: u32) -> Option<i128> {
    let [x, y, p] = c;
    let u: V = std::array::from_fn(|i| x[i] - s[0][i]);
    let v: V = std::array::from_fn(|i| y[i] - s[1][i]);
    let square: V = std::array::from_fn(|i| u[i] * u[i] + v[i] * v[i]);
    if (0..15).all(|i| 4 * square[i] <= 9 * p[i] * p[i]) {
        return Some(0);
    }
    let mixed = (0..15).any(|i| 4 * square[i] < 9 * p[i] * p[i]);
    if mixed && remaining > if next.is_some() { 3 } else { 0 } {
        return None;
    }
    let a = u.iter().sum::<i128>() / 15;
    let b = v.iter().sum::<i128>() / 15;
    let d = (a * a + b * b).isqrt();
    if d == 0 {
        return None;
    }
    let mut lo = i128::MAX;
    let mut hi = 0;
    let mut transverse = 0;
    let mut q = [0; 15];
    let mut margin = [0; 15];
    let mut min_h = i128::MAX;
    let mut max_h = 0;
    let mut nlo = i128::MAX;
    let mut nhi = 0;
    for i in 0..15 {
        let dot = a * u[i] + b * v[i];
        if dot <= d {
            return None;
        }
        lo = lo.min(dot / (d + 1));
        hi = hi.max(up(dot, d));
        q[i] = (a * v[i] - b * u[i]) / d;
        transverse = transverse.max(q[i].abs() + 1);
        let n = square[i].isqrt();
        nlo = nlo.min(n);
        nhi = nhi.max(n + 1);
        let h = n - 3 * p[i] / 2;
        min_h = min_h.min(h - 1);
        max_h = max_h.max(h + 1);
        margin[i] = h.max(0);
        if h > 0 {
            s[0][i] += h * u[i] / n;
            s[1][i] += h * v[i] / n;
        }
    }

    // |atan(q/l)-atan(q'/l')| <= |q-q'|/L + V |l-l'|/L^2.
    // The projected transverse numerator uses a common denominator d
    // no larger than the true axis length. Two units cover truncation.
    let turn = edge_width(&q) + 2 + up(transverse * (hi - lo), lo);
    let spread = edge_width(&margin) + 2 + up(max_h * (nhi - nlo), nlo);
    // The standard deviation of any scalar projection is <= one
    // edge width by the four-draw variance bound. For the vector
    // variance use the scalar angle and the 1-Lipschitz circle map.
    let angle = up(nhi * turn, lo);
    let bend = up(angle * angle, 2 * lo).min(up(transverse * transverse, 2 * lo));
    let span = max_h - min_h.max(0) + up(max_h * (nhi - nlo), nlo);
    let cov = up(spread * turn, lo).min(up(span * transverse, 2 * lo));
    // The secant of the positive part on [-a,b] has its worst
    // excess a*b/(a+b) at zero, including mixed controls.
    let kink = if mixed && min_h < 0 {
        up(max_h * (-min_h), max_h - min_h)
    } else {
        0
    };
    let radial = carry(2 * bend + kink, lo, &u, &v, c, next);
    Some(radial + cov + 4)
}

fn leaf(history: &[Input], r: &Rules, remaining: u32) -> Option<(Slip, i128)> {
    let mut slip = [[0; 15]; 2];
    let mut error = 0;
    // Telescope one local interpolation defect at a time, with exact
    // nonlinear updates after it. Each radial part uses only the next
    // step. All other terms use nonexpansivity.
    for (i, c) in history.iter().enumerate() {
        error += angular(&mut slip, c, history.get(i + 1), remaining)?;
    }
    Some((slip.map(|v| full(&v, r)), error + 30))
}
