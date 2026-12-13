// Append to the point kernel of tangent_path.rs. Use the very same quadrature
// points for all three histories, including at opening and load reversals.
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    assert_eq!(args.len(), 6);
    let paths: [_; 3] = std::array::from_fn(|i| read(Path::new(&args[i]), 3 * N));
    let grid = read(Path::new(&args[3]), N + 1);
    let out = Path::new(&args[4]);
    let stop = Path::new(&args[5]);
    let steps = paths[0].len() / (3 * N);
    assert!(paths.iter().all(|v| v.len() == steps * 3 * N));
    let weight: f64 = grid.chunks_exact(N + 1).map(|v| v[0]).sum();
    assert!((weight - 1.).abs() < 1e-10);
    let mut forces = vec![[0.; SIZE]; steps];
    let mut stats = vec![[0.; 7]; steps];
    const BATCH: usize = 64;
    for (block, chunk) in grid.chunks((N + 1) * BATCH).enumerate() {
        if stop.exists() {
            return Err(std::io::Error::other("stop requested"));
        }
        let mut points: Vec<[Point; 3]> = chunk
            .chunks_exact(N + 1)
            .map(|v| std::array::from_fn(|_| Point::new(v)))
            .collect();
        for t in 0..steps {
            let row = &mut stats[t];
            let range = t * 3 * N..(t + 1) * 3 * N;
            for (i, [a, b, c]) in points.iter_mut().enumerate() {
                a.step(&paths[0][range.clone()], &mut [0.; SIZE]);
                b.step(&paths[1][range.clone()], &mut [0.; SIZE]);
                c.step(&paths[2][range.clone()], &mut forces[t]);
                let [x, y] = a.state.slip;
                let [u, v] = b.state.slip;
                let [p, q] = c.state.slip;
                let (dx, dy) = (x - u, y - v);
                let (ex, ey) = (u - p, v - q);
                let (fx, fy) = (x - p, y - q);
                let coarse = dx * dx + dy * dy;
                let fine = ex * ex + ey * ey;
                let dot = dx * ex + dy * ey;
                row[0] += a.weight * coarse;
                row[1] += a.weight * fine;
                row[2] += a.weight * dot;
                row[3] += a.weight * (fx * fx + fy * fy);
                if fine > row[4] {
                    row[4] = fine;
                    row[5] = (block * BATCH + i) as f64;
                }
                if dot < 0. {
                    row[6] += a.weight;
                }
            }
        }
    }
    for (name, values) in [
        ("forces.bin", forces.as_flattened()),
        ("stats.bin", stats.as_flattened()),
    ] {
        let mut writer = BufWriter::new(File::create_new(out.join(name))?);
        for v in values {
            assert!(v.is_finite());
            writer.write_all(&v.to_le_bytes())?;
        }
        writer.flush()?;
    }
    Ok(())
}
