//! Independent coordinate relaxation experiment on a stored GMRES candidate.
//! Both residuals use the original unscaled matrix and right-hand side.
use std::io::Write;
use std::path::Path;

struct System {
    rows: Vec<usize>,
    cols: Vec<usize>,
    values: Vec<f64>,
    rhs: Vec<f64>,
}

impl System {
    fn load(bytes: &[u8], n: usize, nz: usize) -> Self {
        assert_eq!(bytes.len(), 8 * (2 * n + 1 + 2 * nz));
        let mut words = bytes
            .chunks_exact(8)
            .map(|v| u64::from_le_bytes(v.try_into().unwrap()));
        let rows: Vec<_> = words.by_ref().take(n + 1).map(|v| v as usize).collect();
        let cols: Vec<_> = words.by_ref().take(nz).map(|v| v as usize).collect();
        let values: Vec<_> = words.by_ref().take(nz).map(f64::from_bits).collect();
        let rhs: Vec<_> = words.map(f64::from_bits).collect();
        assert_eq!(rows[0], 0);
        assert_eq!(rows[n], nz);
        assert!(rows.windows(2).all(|r| r[0] < r[1]));
        assert!(values.iter().chain(&rhs).all(|v| v.is_finite()));
        for r in rows.windows(2) {
            let columns = &cols[r[0]..r[1]];
            assert!(columns.windows(2).all(|p| p[0] < p[1]) && columns.last().unwrap() < &n);
        }
        Self {
            rows,
            cols,
            values,
            rhs,
        }
    }

    fn standard(&self, i: usize, x: &[f64]) -> f64 {
        let sum: f64 = (self.rows[i]..self.rows[i + 1])
            .map(|k| self.values[k] * x[self.cols[k]])
            .sum();
        self.rhs[i] - sum
    }

    fn accurate(&self, i: usize, x: &[f64]) -> f64 {
        let mut hi = self.rhs[i];
        let mut lo = 0.;
        for k in self.rows[i]..self.rows[i + 1] {
            let a = -self.values[k];
            let v = x[self.cols[k]];
            let p = a * v;
            let s = hi + p;
            let z = s - hi;
            lo += ((hi - (s - z)) + (p - z)) + a.mul_add(v, -p);
            hi = s;
        }
        hi + lo
    }

    fn columns(&self) -> Vec<Vec<(usize, f64)>> {
        let mut columns = vec![vec![]; self.rhs.len()];
        for i in 0..self.rhs.len() {
            for k in self.rows[i]..self.rows[i + 1] {
                let a = self.values[k];
                if a != 0. {
                    columns[self.cols[k]].push((i, a));
                }
            }
        }
        columns
    }

    fn sweep(&self, x: &mut [f64], columns: &[Vec<(usize, f64)>], reverse: bool) -> usize {
        let n = x.len();
        let mut r: Vec<_> = (0..n).map(|i| self.accurate(i, x)).collect();
        let mut ordinary: Vec<_> = (0..n).map(|i| self.standard(i, x)).collect();
        let mut changed = 0;
        for k in 0..n {
            if k % 256 == 0 {
                assert!(!Path::new("stop").exists(), "stop requested");
            }
            let j = if reverse { n - 1 - k } else { k };
            let before = x[j];
            let mut best = before;
            let mut loss = 0.;
            let mut projection = 0.;
            let mut square = 0.;
            for &(i, a) in &columns[j] {
                projection += a * r[i];
                square += a * a;
                loss += r[i] * r[i] + ordinary[i] * ordinary[i];
            }
            assert!(square > 0. && square.is_finite() && loss.is_finite());
            let optimum = before + projection / square;
            // Include the two nearest representable neighbours in case rounding
            // changes the local minimum of the two residual norms.
            for trial in [
                optimum,
                optimum.next_down(),
                optimum.next_up(),
                before.next_down(),
                before.next_up(),
            ] {
                if !trial.is_finite() || trial == before || trial == best {
                    continue;
                }
                x[j] = trial;
                let mut score = 0.;
                for &(i, a) in &columns[j] {
                    let u = self.standard(i, x);
                    let v = r[i] - a * (trial - before);
                    score += u * u + v * v;
                }
                if score < loss {
                    loss = score;
                    best = trial;
                }
            }
            x[j] = best;
            if best != before {
                for &(i, _) in &columns[j] {
                    ordinary[i] = self.standard(i, x);
                    r[i] = self.accurate(i, x);
                }
                changed += 1;
            }
        }
        changed
    }

    fn report(&self, x: &[f64], iteration: usize, changed: usize) {
        let norm = |v: &[f64]| v.iter().map(|t| t * t).sum::<f64>().sqrt();
        let ordinary: Vec<_> = (0..x.len()).map(|i| self.standard(i, x)).collect();
        let r: Vec<_> = (0..x.len()).map(|i| self.accurate(i, x)).collect();
        let rhs = norm(&self.rhs);
        assert!(rhs > 0. && rhs.is_finite());
        println!(
            "{iteration},{changed},{},{}",
            norm(&ordinary) / rhs,
            norm(&r) / rhs
        );
    }
}

fn main() {
    let a = System::load(&std::fs::read("system.bin").unwrap(), 19320, 861944);
    let columns = a.columns();
    let mut x: Vec<f64> = std::fs::read("candidate.bin")
        .unwrap()
        .chunks_exact(8)
        .map(|p| f64::from_le_bytes(p.try_into().unwrap()))
        .collect();
    assert_eq!(x.len(), a.rhs.len());
    assert!(x.iter().all(|t| t.is_finite()));
    a.report(&x, 0, 0);
    for step in 1..=4 {
        let changed = a.sweep(&mut x, &columns, step % 2 == 0);
        a.report(&x, step, changed);
        let mut f = std::io::BufWriter::new(
            std::fs::File::create_new(format!("sweep-{step}.bin")).unwrap(),
        );
        for value in &x {
            f.write_all(&value.to_le_bytes()).unwrap();
        }
        f.flush().unwrap();
    }
}
