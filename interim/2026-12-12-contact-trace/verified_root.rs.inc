// A floating proposal never sets a bound. Verify the integer remainder
// before accepting; fall back to the original integer root on a miss.
#[inline(always)]
fn verified_root(n: i128) -> i128 {
    if !(1..(1i128 << 124)).contains(&n) {
        return n.isqrt();
    }
    let t = (n as f64).sqrt();
    let x = t as i64 as i128;
    let delta = ((n - x * x) as f64 / (2.0 * t)) as i64;
    if !(-4096..=4096).contains(&delta) {
        return n.isqrt();
    }
    let z = x + i128::from(delta);
    let q = z - i128::from(z * z > n);
    let remainder = n - q * q;
    if q >= 0 && remainder >= 0 && remainder <= 2 * q {
        q
    } else {
        n.isqrt()
    }
}

fn check_rules(r: &Rules) {
    for j in 0..15 {
        let mut basis = [0; 15];
        basis[j] = 16;
        for (k, op) in r.children.iter().enumerate() {
            assert_eq!(restrict_fast(basis, k), restrict(basis, op));
            let mut dst = [0; 15];
            for &(a, b, weight) in op {
                dst[b] += weight * basis[a];
            }
            assert_eq!(transpose_fast(basis, k), dst);
        }
        basis[j] = MASS_DEN;
        assert_eq!(mass_fast(&basis), full(&basis, r));
    }
}
