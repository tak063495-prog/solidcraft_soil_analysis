// Reuse the integer quartic child restrictions from normal_partial.rs.
// Each coefficient is enclosed by [x,x+e] in units of 2^-60 m.
const Q: i128 = 1 << 32;
type Bounds = [i128; 2];

fn ceil(n: i128, d: i128) -> i128 {
    -(-n).div_euclid(d)
}

fn duration(a: i128, b: i128) -> Bounds {
    if a.min(b) >= 0 {
        return [Q, Q];
    }
    if a.max(b) <= 0 {
        return [0, 0];
    }
    let u = a.max(b) * Q;
    let v = (a - b).abs();
    [u / v, ceil(u, v)]
}

#[derive(Clone, Copy)]
struct Range {
    lo: i128,
    hi: i128,
    sum: i128,
}
impl Range {
    fn new(c: &V, e: i128) -> Self {
        Self {
            lo: *c.iter().min().unwrap(),
            hi: c.iter().max().unwrap() + e,
            sum: c.iter().sum(),
        }
    }
    fn size(self) -> i128 {
        self.hi - self.lo
    }
    fn abs(self) -> i128 {
        self.lo.abs().max(self.hi.abs())
    }
}

fn product(t: Range, e: i128, f: Bounds) -> Bounds {
    let a = t.sum;
    let b = t.sum + 15 * e;
    [
        (a * if a < 0 { f[1] } else { f[0] }).div_euclid(15 * Q),
        ceil(b * if b > 0 { f[1] } else { f[0] }, 15 * Q),
    ]
}

fn bound(t: Range, a: Range, b: Range, e: i128, f: Bounds) -> Bounds {
    let mid = (f[0] + f[1]) / 2;
    let [lo, hi] = product(t, e, [mid, mid]);
    let r = ceil(t.abs() * (f[1] - mid), Q);
    let mut outer = [lo - r, hi + r];

    // Where the crossing direction is uniform, F=N/D. Relate its area
    // mean to mean(N)/mean(D) through cov(F,D), without dividing by zero.
    let bottom = if a.lo >= 0 && b.hi <= 0 {
        a.lo - b.hi
    } else if b.lo >= 0 && a.hi <= 0 {
        b.lo - a.hi
    } else {
        0
    };
    // For extreme denominator variation use only the midpoint enclosure.
    // Keep the product by Q below the signed i128 limit.
    if bottom > 0 && a.size() + b.size() <= bottom * (1 << 24) {
        let v = [
            duration(a.sum, b.sum)[0],
            duration(a.sum + 15 * e, b.sum + 15 * e)[1],
        ];
        let [x, y] = product(t, e, v);
        let size = t.size() + ceil(t.abs() * (a.size() + b.size()), bottom);
        let pad = ceil((f[1] - f[0]) * size, 4 * Q);
        outer[0] = outer[0].max(x - pad);
        outer[1] = outer[1].min(y + pad);
    }
    assert!(outer[0] <= outer[1]);
    outer
}

fn travel(data: &[V; 4], rules: &Rules, e: i128, depth: u32, visits: &mut u64) -> [Bounds; 2] {
    *visits += 1;
    let [a, b, x, y] = data.each_ref().map(|v| Range::new(v, e));
    let f = [duration(a.lo, b.lo)[0], duration(a.hi, b.hi)[1]];
    if f[0] == f[1] {
        return [product(x, e, f), product(y, e, f)];
    }
    if depth == 0 {
        return [bound(x, a, b, e, f), bound(y, a, b, e, f)];
    }
    let mut sum = [[0; 2]; 2];
    for map in &rules.children {
        let mut child = [[0; 15]; 4];
        for &(i, j, w) in map {
            for k in 0..4 {
                child[k][i] += w * data[k][j];
            }
        }
        for v in child.iter_mut().flatten() {
            *v >>= 4;
        }
        let result = travel(&child, rules, e + 1, depth - 1, visits);
        for k in 0..2 {
            sum[k][0] += result[k][0];
            sum[k][1] += result[k][1];
        }
    }
    sum.map(|[lo, hi]| [lo.div_euclid(4), ceil(hi, 4)])
}

fn main() {
    let rules = rules();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut fields = line.split_whitespace();
        let depth: u32 = fields.next().unwrap().parse().unwrap();
        assert!(depth <= 12);
        let data = std::array::from_fn(|_| {
            std::array::from_fn(|_| {
                let x: i128 = fields.next().unwrap().parse().unwrap();
                assert!(x.abs() <= 1 << 60);
                x
            })
        });
        assert!(fields.next().is_none());
        let mut visits = 0;
        let [[a, b], [c, d]] = travel(&data, &rules, 1, depth, &mut visits);
        println!("{a} {b} {c} {d} {visits}");
    }
}
