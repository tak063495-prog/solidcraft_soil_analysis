//! C-02 fixed displacement replay. Each quadrature point starts with no shear or slip.
//! Input arrays are little-endian binary64. No simulation checkpoint is modified.
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

const N: usize = 25;
const WIDTH: f64 = 5.0e-5;
const KT: f64 = 2.0e5;
const SIZE: usize = 2 * N + 7;

#[derive(Default)]
struct State {
    last: [f64; 3],
    shear: [f64; 2],
    slip: [f64; 2],
}

impl State {
    fn apply(&mut self, target: [f64; 3]) -> (usize, usize) {
        let delta: [f64; 3] = std::array::from_fn(|i| target[i] - self.last[i]);
        let distance = delta.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(distance.is_finite() && distance < 1.);
        let count = ((distance / WIDTH).ceil() as usize).max(1);
        let step = delta.map(|v| v / count as f64);
        let mut elastic = self.shear.map(|v| v / KT);
        let mut status = 0;
        for k in 0..count {
            let a = self.last[2] + k as f64 * step[2];
            let b = if k + 1 == count {
                target[2]
            } else {
                a + step[2]
            };
            let fraction = if a.max(b) <= 0. {
                1.
            } else if a.min(b) > 0. {
                0.
            } else {
                -a.min(b) / (a - b).abs()
            };
            let trial = [
                elastic[0] + fraction * step[0],
                elastic[1] + fraction * step[1],
            ];
            let length = trial[0].hypot(trial[1]);
            let radius = 1.5 * (-b).max(0.);
            let slide = length > radius;
            let factor = if slide { radius / length } else { 1. };
            for j in 0..2 {
                elastic[j] = factor * trial[j];
                self.slip[j] += trial[j] - elastic[j];
            }
            status = if b > 0. { 0 } else { 1 + usize::from(slide) };
        }
        self.shear = elastic.map(|v| v * KT);
        self.last = target;
        (status, count)
    }
}

struct Point {
    weight: f64,
    shape: Vec<(usize, f64)>,
    state: State,
}

impl Point {
    fn new(v: &[f64]) -> Self {
        assert!(v[0] > 0. && (v[1..].iter().sum::<f64>() - 1.).abs() < 5e-13);
        let shape = v[1..]
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, x)| x != 0.)
            .collect();
        Self {
            weight: v[0],
            shape,
            state: State::default(),
        }
    }

    fn step(&mut self, row: &[f64], out: &mut [f64; SIZE]) {
        let mut end = [0.; 3];
        for &(i, a) in &self.shape {
            for k in 0..3 {
                end[k] += a * row[3 * i + k];
            }
        }
        let (status, n) = self.state.apply(end);
        let weighted = self.state.shear.map(|v| self.weight * v);
        for &(i, a) in &self.shape {
            out[2 * i] += a * weighted[0];
            out[2 * i + 1] += a * weighted[1];
        }
        let [a, b] = self.state.slip;
        out[2 * N] += self.weight * a;
        out[2 * N + 1] += self.weight * b;
        out[2 * N + 2] += self.weight * (a * a + b * b);
        out[2 * N + 3 + status] += 1.;
        out[2 * N + 6] += n as f64;
    }
}

fn read(path: &Path, width: usize) -> Vec<f64> {
    let bytes = std::fs::read(path).unwrap();
    assert!(!bytes.is_empty() && bytes.len().is_multiple_of(width * 8));
    let a: Vec<_> = bytes
        .chunks_exact(8)
        .map(|s| f64::from_le_bytes(s.try_into().unwrap()))
        .collect();
    assert!(a.iter().all(|v| v.is_finite()));
    a
}

fn main() {
    let args: Vec<_> = env::args_os().skip(1).collect();
    assert_eq!(args.len(), 4);
    let history = read(Path::new(&args[0]), 3 * N);
    let grid = read(Path::new(&args[1]), N + 1);
    let stop = Path::new(&args[3]);
    let weight: f64 = grid.chunks_exact(N + 1).map(|p| p[0]).sum();
    assert!((weight - 1.).abs() < 1e-10);
    let mut result = vec![[0.; SIZE]; history.len() / (3 * N)];
    // Retain a small batch of quadrature states in cache. Every point sees
    // all increments in chronological order, including unloading and opening.
    for chunk in grid.chunks((N + 1) * 128) {
        if stop.exists() {
            std::process::exit(2);
        }
        let mut points: Vec<_> = chunk.chunks_exact(N + 1).map(Point::new).collect();
        for (u, out) in history.chunks_exact(3 * N).zip(&mut result) {
            for p in &mut points {
                p.step(u, out);
            }
        }
    }
    let mut out = BufWriter::new(File::create_new(&args[2]).unwrap());
    for row in result {
        for v in row {
            assert!(v.is_finite());
            out.write_all(&v.to_le_bytes()).unwrap();
        }
    }
    out.flush().unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compression_stick_then_slide_then_separate() {
        let mut s = State::default();
        assert_eq!(s.apply([0., 0., -2e-6]), (1, 1));
        assert_eq!(s.apply([1e-6, 0., -2e-6]), (1, 1));
        assert_eq!(s.apply([4e-6, 0., -2e-6]), (2, 1));
        assert!((s.shear[0] - 0.6).abs() < 1e-14);
        assert!((s.slip[0] - 1e-6).abs() < 1e-19);
        assert_eq!(s.apply([6e-6, 0., 2e-6]), (0, 1));
        assert_eq!(s.shear, [0., 0.]);
        assert!((s.slip[0] - 5e-6).abs() < 1e-19);
        assert_eq!(s.apply([6e-6, 2e-6, 2e-6]), (0, 1));
        assert_eq!(s.slip[1], 0.);
        assert_eq!(s.apply([6e-6, 4e-6, -2e-6]), (1, 1));
        assert!((s.shear[1] - 0.2).abs() < 1e-14);
    }

    #[test]
    fn multiple_partitions_preserve_displacement_identity() {
        let mut s = State::default();
        let (state, parts) = s.apply([1.5e-4, -1.2e-4, -2e-5]);
        assert_eq!((state, parts), (2, 4));
        for k in 0..2 {
            assert!((s.last[k] - s.shear[k] / KT - s.slip[k]).abs() < 1e-18);
        }
        assert!((s.shear[0].hypot(s.shear[1]) - 6.).abs() < 1e-12);
    }
}
