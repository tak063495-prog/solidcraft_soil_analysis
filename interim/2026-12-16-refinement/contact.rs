//! Tile the two quartic faces. A trial never mutates the accepted contact history.
//! Inputs and outputs are little-endian binary64. No external crates.
use std::io::{self, BufReader, BufWriter, Read, Write};

const TILE: usize = 256;
type Row = [f64; TILE];
type Jump = [[f64; 3]; 15];
fn read<const N: usize>(r: &mut impl Read) -> [f64; N] {
    std::array::from_fn(|_| {
        let mut b = [0; 8];
        r.read_exact(&mut b).unwrap();
        let v = f64::from_le_bytes(b);
        assert!(v.is_finite());
        v
    })
}

fn segment(old: f64, end: f64) -> f64 {
    if old.max(end) <= 0. {
        1.
    } else if old.min(end) >= 0. {
        0.
    } else {
        -old.min(end) / (end - old).abs()
    }
}

fn project(mut e: [f64; 2], a: f64, z: f64, dx: f64, dy: f64, n: usize) -> [f64; 2] {
    for k in 0..n {
        let b = a + (z - a) * (k as f64 / n as f64);
        let c = if k + 1 == n {
            z
        } else {
            a + (z - a) * ((k + 1) as f64 / n as f64)
        };
        let f = segment(b, c) / n as f64;
        e[0] += dx * f;
        e[1] += dy * f;
        let rad = 1.5 * (-c).max(0.);
        let norm = e[0].hypot(e[1]);
        if norm > rad {
            e[0] *= rad / norm;
            e[1] *= rad / norm;
        }
    }
    e
}

fn call(
    shape: &[Row; 16],
    old: &[Row; 5],
    next: &mut [Row; 5],
    nodes: &Jump,
    mode: u8,
    sum: &mut [[f64; 2]; 15],
) -> usize {
    for r in &mut next[..3] {
        r.fill(0.);
    }
    for (i, p) in nodes.iter().enumerate() {
        for k in 0..TILE {
            for j in 0..3 {
                next[j][k] = p[j].mul_add(shape[i][k], next[j][k]);
            }
        }
    }
    let mut parts = TILE;
    let mut v = [[0.; TILE]; 2];
    for k in 0..TILE {
        let a = old[2][k];
        let z = next[2][k];
        let dx = next[0][k] - old[0][k];
        let dy = next[1][k] - old[1][k];
        let ds = dx * dx + dy * dy + (z - a) * (z - a);
        let elastic = if mode == 2 {
            [next[0][k], next[1][k]]
        } else if mode == 3 || z >= 0. {
            [0., 0.]
        } else if ds > (5e-5f64).powi(2) {
            let n = (ds.sqrt() / 5e-5).ceil() as usize;
            assert!(n <= 128);
            parts += n - 1;
            project([old[3][k], old[4][k]], a, z, dx, dy, n)
        } else {
            let f = if a <= 0. { 1. } else { z / (z - a) };
            let x = old[3][k] + f * dx;
            let y = old[4][k] + f * dy;
            let r = -1.5 * z;
            let b = x * x + y * y;
            if b > r * r {
                let q = r / b.sqrt();
                [q * x, q * y]
            } else {
                [x, y]
            }
        };
        for j in 0..2 {
            next[3 + j][k] = elastic[j];
            v[j][k] = shape[15][k] * elastic[j];
        }
    }
    // Lane-local accumulation keeps the reduction short and vectorizable.
    for i in 0..15 {
        let mut lane = [[0.; 8]; 2];
        for block in 0..TILE / 8 {
            for j in 0..8 {
                let k = 8 * block + j;
                lane[0][j] = shape[i][k].mul_add(v[0][k], lane[0][j]);
                lane[1][j] = shape[i][k].mul_add(v[1][k], lane[1][j]);
            }
        }
        for j in 0..2 {
            sum[i][j] += lane[j].iter().sum::<f64>();
        }
    }
    parts
}

fn main() {
    let mut r = BufReader::with_capacity(1 << 20, io::stdin().lock());
    let mut w = BufWriter::new(io::stdout().lock());
    let count = read::<1>(&mut r)[0] as usize;
    assert!(count > 0 && count <= 100000);
    let grid: Vec<[Row; 16]> = (0..count)
        .map(|_| std::array::from_fn(|_| read(&mut r)))
        .collect();
    let mut old = vec![[[0.; TILE]; 5]; 2 * count];
    let mut next = old.clone();
    let mut prepared = false;
    loop {
        let mut cmd = [0];
        if r.read_exact(&mut cmd).is_err() {
            break;
        }
        let mode = cmd[0];
        if mode == 0 {
            assert!(prepared);
            std::mem::swap(&mut next, &mut old);
            prepared = false;
            continue;
        }
        assert!((1..=3).contains(&mode));
        let mut parts = 0;
        for face in 0..2 {
            let u: Jump = std::array::from_fn(|_| read(&mut r));
            let mut sum = [[0.; 2]; 15];
            for (q, h) in grid.iter().enumerate() {
                let id = face * count + q;
                parts += call(h, &old[id], &mut next[id], &u, mode, &mut sum);
            }
            for pair in sum {
                for x in pair {
                    w.write_all(&(x * 2e5).to_le_bytes()).unwrap();
                }
            }
        }
        w.write_all(&(parts as f64).to_le_bytes()).unwrap();
        w.flush().unwrap();
        prepared = true;
    }
}
