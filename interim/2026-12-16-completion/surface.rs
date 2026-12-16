//! Adaptive surface integration for a prescribed continuous-displacement history.
//! Optional interpolation of an incoming smooth patch is checked separately
//! against full replay. Unsampled increments still update the friction memory.
use std::{
    io::{self, Read, Write},
    sync::atomic::{AtomicUsize, Ordering},
};

type Point = [f64; 3];
type Tri = [Point; 3];
type Jump = [[f64; 3]; 15];
type Force = [f64; 30];
type Row = [f64; N];
const N: usize = 56;
const ROOT: Tri = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
struct Inputs {
    history: Vec<Jump>,
    points: [Point; N],
    weights: Row,
    fine: usize,
    stick: bool,
    cache: Vec<[f64; 2]>,
    degree: usize,
    guard: usize,
    memory: usize,
    interpolation: f64,
    projector: Box<[Row; 15]>,
    base: Box<[Row; 15]>,
    children: Box<[[Row; 15]; 4]>,
    depth: usize,
    tol: f64,
    exponent: f64,
}
struct Output {
    q: Vec<Force>,
    error: Vec<Force>,
    l1: Vec<f64>,
    depth: Vec<usize>,
    count: Vec<usize>,
    exhausted: Vec<usize>,
    visits: usize,
}
impl Output {
    fn new(n: usize) -> Self {
        Self {
            q: vec![[0.; 30]; n],
            error: vec![[0.; 30]; n],
            l1: vec![0.; n],
            depth: vec![0; n],
            count: vec![0; n],
            exhausted: vec![0; n],
            visits: 0,
        }
    }
    fn merge(&mut self, o: &Output) {
        self.visits += o.visits;
        for i in 0..o.q.len() {
            for j in 0..30 {
                self.q[i][j] += o.q[i][j];
                self.error[i][j] += o.error[i][j];
            }
            self.depth[i] = self.depth[i].max(o.depth[i]);
            self.count[i] += o.count[i];
            self.exhausted[i] += o.exhausted[i];
            self.l1[i] += o.l1[i];
        }
    }
}
fn split([a, b, c]: Tri) -> [Tri; 4] {
    let mid = |a: Point, b: Point| std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
    let (d, e, f) = (mid(a, b), mid(b, c), mid(c, a));
    [[a, d, f], [d, b, e], [f, e, c], [d, e, f]]
}
fn shapes(t: Tri, p: &[Point; N]) -> [Row; 15] {
    let mut shape = [[0.; N]; 15];
    for (k, w) in p.iter().enumerate() {
        let mut a = [[1.; 5]; 3];
        for i in 0..3 {
            let u = 4. * (w[0] * t[0][i] + w[1] * t[1][i] + w[2] * t[2][i]);
            for j in 0..4 {
                a[i][j + 1] = a[i][j] * (u - j as f64) / (j + 1) as f64;
            }
        }
        let mut m = 0;
        for i in 0..5 {
            for j in 0..5 - i {
                shape[m][k] = a[0][i] * a[1][j] * a[2][4 - i - j];
                m += 1;
            }
        }
    }
    shape
}
#[inline(always)]
fn interpolate(z: &Jump, s: &[Row; 15]) -> [Row; 3] {
    let mut r = [[0f64; N]; 3];
    for i in 0..15 {
        for (j, row) in r.iter_mut().enumerate() {
            for k in 0..N {
                row[k] = z[i][j].mul_add(s[i][k], row[k]);
            }
        }
    }
    r
}
#[inline(always)]
fn project(mut x: f64, mut y: f64, a: f64, b: f64, dx: f64, dy: f64) -> (f64, f64, u8) {
    if b >= 0. {
        return (0., 0., 1);
    }
    let dz = b - a;
    let l2 = dx * dx + dy * dy + dz * dz;
    let n = if l2 > 5e-5f64.powi(2) {
        (l2.sqrt() / 5e-5).ceil() as usize
    } else {
        1
    };
    assert!((1..=128).contains(&n));
    let mut state = 2;
    let mut lo = a;
    for i in 1..=n {
        let hi = if i == n {
            b
        } else {
            a + dz * (i as f64 / n as f64)
        };
        if hi >= 0. {
            x = 0.;
            y = 0.;
        } else {
            let f = if lo <= 0. { 1. } else { hi / (hi - lo) };
            x += dx * (f / n as f64);
            y += dy * (f / n as f64);
            let radius = -1.5 * hi;
            let s = x * x + y * y;
            state = 2;
            if s > radius * radius {
                state = 4;
                let r = radius / s.sqrt();
                x *= r;
                y *= r;
            }
        }
        lo = hi;
    }
    (x, y, state)
}

fn smooth(m: &Inputs, e: &[Row; 2]) -> Option<Jump> {
    let mut coeff = [[0.; 3]; 15];
    for i in 0..15 {
        for component in 0..2 {
            let mut s = [0.; 8];
            for k in 0..N {
                s[k % 8] += m.projector[i][k] * e[component][k];
            }
            coeff[i][component] = s.iter().sum();
        }
    }
    let test = interpolate(&coeff, &m.base);
    for c in 0..2 {
        for k in 0..N {
            if (test[c][k] - e[c][k]).abs() > m.interpolation {
                return None;
            }
        }
    }
    Some(coeff)
}

fn visit(
    m: &Inputs,
    t: Tri,
    depth: usize,
    active: &[usize],
    out: &mut Output,
    seed: Option<(usize, [Row; 2])>,
) {
    let basis = shapes(t, &m.points);
    let start = seed.as_ref().map_or(0, |p| p.0);
    let mut prev = interpolate(&m.history[start], &basis);
    let mut e = if let Some((_, value)) = seed {
        value
    } else if m.stick {
        [prev[0], prev[1]]
    } else if m.degree > 0 {
        let mut data = [[0.; N]; 2];
        for k in 0..N {
            let [a, b, c] = m.points[k];
            let z = |j: usize| a * t[0][j] + b * t[1][j] + c * t[2][j];
            let x = 2. * z(0) - 1.;
            let y = if z(1) + z(2) > 1e-18 {
                2. * z(1) / (z(1) + z(2)) - 1.
            } else {
                0.
            };
            let mut u = [0.; 40];
            let mut v = [0.; 40];
            u[0] = 1.;
            v[0] = 1.;
            u[1] = x;
            v[1] = y;
            for j in 2..m.degree {
                u[j] = 2. * x * u[j - 1] - u[j - 2];
                v[j] = 2. * y * v[j - 1] - v[j - 2];
            }
            for i in 0..m.degree {
                for j in 0..m.degree {
                    let w = u[i] * v[j];
                    for r in 0..2 {
                        data[r][k] += w * m.cache[i * m.degree + j][r];
                    }
                }
            }
        }
        data
    } else {
        [[0.; N]; 2]
    };
    let h = 0.5f64.powi(depth as i32);
    let scale = 1e5 * h * h;
    let tol = m.tol * h.powf(m.exponent);
    let mut next = 0;
    let mut refine = Vec::new();
    let last = *active.last().unwrap();
    let mut candidates = Vec::new();
    let mut remember_until = 0;
    out.visits += (last - start) * N;
    for j in start + 1..=last {
        let z = interpolate(&m.history[j], &basis);
        let mut kinds = 0u8;
        for k in 0..N {
            let r = project(
                e[0][k],
                e[1][k],
                prev[2][k],
                z[2][k],
                z[0][k] - prev[0][k],
                z[1][k] - prev[1][k],
            );
            e[0][k] = r.0;
            e[1][k] = r.1;
            kinds |= r.2;
        }
        prev = z;
        // A crossing can leave a kink in the shear field after the current
        // probes have returned to a common branch. Do not coarsen immediately.
        if kinds.count_ones() > 1 {
            remember_until = j + 128;
        } else if kinds == 1 {
            remember_until = 0;
        }
        if m.interpolation > 0.
            && refine.is_empty()
            && j < last
            && (j % 8 == 0 || active[next] == j + 1)
            && kinds.count_ones() == 1
        {
            candidates.push((j, e));
        }
        if active[next] != j {
            continue;
        }
        next += 1;
        if (kinds.count_ones() > 1 && depth < m.guard) || (j <= remember_until && depth < m.memory)
        {
            refine.push(j);
            continue;
        }
        let mut q = [0.; 30];
        let mut gap = [0.; 30];
        for b in 0..2 {
            let mut weighted = [0.; N];
            for k in 0..N {
                weighted[k] = e[b][k] * m.weights[k];
            }
            for i in 0..15 {
                let mut a = [0.; 8];
                let mut c = [0.; 8];
                for k in 0..N {
                    let f = basis[i][k] * weighted[k];
                    if k < m.fine {
                        a[k % 8] += f;
                    } else {
                        c[k % 8] += f;
                    }
                }
                let u = a.iter().sum::<f64>() * scale;
                q[2 * i + b] = u;
                gap[2 * i + b] = u - c.iter().sum::<f64>() * scale;
            }
        }
        let dist = gap.iter().map(|x| x * x).sum::<f64>().sqrt();
        if dist > tol && depth < m.depth {
            refine.push(j);
            continue;
        }
        let i = j - 1;
        if dist > tol {
            out.exhausted[i] += 1;
        }
        out.depth[i] = out.depth[i].max(depth);
        out.count[i] += 1;
        out.l1[i] += dist;
        for b in 0..30 {
            out.q[i][b] += q[b];
            out.error[i][b] += gap[b];
        }
    }
    if !refine.is_empty() {
        let mut checkpoint = None;
        for (j, data) in candidates.iter().rev() {
            if *j >= refine[0] {
                continue;
            }
            if let Some(coef) = smooth(m, data) {
                checkpoint = Some((*j, coef));
                break;
            }
        }
        if checkpoint.is_none()
            && let Some((j, data)) = seed
            && let Some(coef) = smooth(m, &data)
        {
            checkpoint = Some((j, coef));
        }
        for (idx, child) in split(t).into_iter().enumerate() {
            let child_initial = checkpoint.as_ref().map(|(j, coeff)| {
                let values = interpolate(coeff, &m.children[idx]);
                (*j, [values[0], values[1]])
            });
            visit(m, child, depth + 1, &refine, out, child_initial);
        }
    }
}

fn main() {
    let mut buf = Vec::new();
    io::stdin().read_to_end(&mut buf).unwrap();
    let mut stream = buf.chunks_exact(8);
    let mut next = || {
        let v = f64::from_le_bytes(stream.next().unwrap().try_into().unwrap());
        assert!(v.is_finite());
        v
    };
    let workers = next() as usize;
    let n = next() as usize;
    let stick = next() == 1.;
    let start = next() as usize;
    let depth = next() as usize;
    let tol = next();
    let exponent = next();
    let fine = next() as usize;
    let guard = next() as usize;
    let degree = next() as usize;
    assert!(degree <= 40 && guard <= depth);
    let cache = (0..degree * degree).map(|_| [next(), next()]).collect();
    let points = std::array::from_fn(|_| std::array::from_fn(|_| next()));
    let weights = std::array::from_fn(|_| next());
    let interpolation = next();
    let projector = Box::new(std::array::from_fn(|_| std::array::from_fn(|_| next())));
    let base = Box::new(shapes(ROOT, &points));
    let children = Box::new(split(ROOT).map(|t| shapes(t, &points)));
    let history = (0..=n)
        .map(|_| std::array::from_fn(|_| std::array::from_fn(|_| next())))
        .collect();
    assert!(stream.remainder().is_empty() && stream.next().is_none());
    assert!(
        (1..=16).contains(&workers)
            && n > 0
            && start <= depth
            && depth <= 18
            && start <= 6
            && tol > 0.
            && fine < N
    );
    let memory = std::env::args()
        .nth(1)
        .map_or(0, |x| x.parse::<usize>().unwrap());
    assert!(memory <= guard);
    let m = Inputs {
        memory,
        history,
        points,
        weights,
        fine,
        cache,
        interpolation,
        projector,
        base,
        children,
        degree,
        guard,
        stick,
        depth,
        tol,
        exponent,
    };
    let mut region = vec![ROOT];
    for _ in 0..start {
        region = region.into_iter().flat_map(split).collect();
    }
    let tasks = AtomicUsize::new(0);
    let active = (1..=n).collect::<Vec<_>>();
    let mut total = Output::new(n);
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..workers {
            handles.push(scope.spawn(|| {
                let mut v = Vec::new();
                loop {
                    let i = tasks.fetch_add(1, Ordering::Relaxed);
                    if i >= region.len() {
                        break;
                    }
                    let mut result = Output::new(n);
                    visit(&m, region[i], start, &active, &mut result, None);
                    v.push((i, result));
                }
                v
            }));
        }
        let mut parts = handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect::<Vec<_>>();
        parts.sort_by_key(|item| item.0);
        for (_, v) in parts {
            total.merge(&v);
        }
    });
    let mut w = io::BufWriter::new(io::stdout().lock());
    for i in 0..n {
        for value in total.q[i].into_iter().chain(total.error[i]).chain([
            total.l1[i],
            total.depth[i] as f64,
            total.count[i] as f64,
            total.exhausted[i] as f64,
            total.visits as f64,
        ]) {
            assert!(value.is_finite());
            w.write_all(&value.to_le_bytes()).unwrap();
        }
    }
}
