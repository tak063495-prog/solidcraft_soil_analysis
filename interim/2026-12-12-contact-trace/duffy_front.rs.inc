// Append to the unchanged Point and State kernels of tangent_path.rs.
const CELLS: usize = 1024;
const PER_CELL: usize = 36;
const STEPS: usize = 4156;

fn parent_points(grid: &[f64], face: usize, cell: usize, children: usize) -> Vec<Point> {
    // The last midpoint split stacks *all* first children before the second ones.
    let mut points = Vec::with_capacity(PER_CELL * children);
    for child in 0..children {
        let offset = ((face * children + child) * CELLS + cell) * PER_CELL * (N + 1);
        for v in grid[offset..offset + PER_CELL * (N + 1)].chunks_exact(N + 1) {
            points.push(Point::new(v));
        }
    }
    let area: f64 = points.iter().map(|p| p.weight).sum();
    assert!((area - 0.5 / CELLS as f64).abs() < 1e-16);
    points
}

fn advance(points: &mut [Point], jump: &[f64], total: &mut [f64; SIZE]) -> [f64; SIZE] {
    let mut row = [0.; SIZE];
    for p in points {
        p.step(jump, &mut row);
    }
    for (v, a) in total.iter_mut().zip(row) {
        *v += a;
    }
    row
}

fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    assert_eq!(args.len(), 3);
    let source = Path::new(&args[0]);
    let out = Path::new(&args[1]);
    let stop = Path::new(&args[2]);
    let history = read(&source.join("jump-5.bin"), 3 * N);
    let coarse = read(&source.join("5/grid.bin"), N + 1);
    let fine = read(&source.join("6/grid.bin"), N + 1);
    let first = read(&source.join("5/right.bin"), SIZE);
    let second = read(&source.join("6/right.bin"), SIZE);
    assert_eq!(history.len(), STEPS * 3 * N);
    assert_eq!(coarse.len(), 2 * CELLS * PER_CELL * (N + 1));
    assert_eq!(fine.len(), 4 * coarse.len());
    assert_eq!(first.len(), STEPS * SIZE);
    assert_eq!(second.len(), STEPS * SIZE);
    let mut totals = vec![[[0.; SIZE]; 2]; STEPS];
    let mut cells = BufWriter::new(File::create_new(out.join("front.bin"))?);
    for id in 0..2 * CELLS {
        if stop.exists() {
            return Err(std::io::Error::other("stopped before next cell"));
        }
        let mut a = parent_points(&coarse, id / CELLS, id % CELLS, 1);
        let mut b = parent_points(&fine, id / CELLS, id % CELLS, 4);
        for (i, jump) in history.chunks_exact(3 * N).enumerate() {
            let x = advance(&mut a, jump, &mut totals[i][0]);
            let y = advance(&mut b, jump, &mut totals[i][1]);
            let mut sum = 0.;
            let mut dot = 0.;
            for j in 0..2 * N {
                let d = y[j] - x[j];
                sum += d * d;
                dot += d * (second[i * SIZE + j] - first[i * SIZE + j]);
            }
            assert!(sum.is_finite() && dot.is_finite());
            // Status at the end of the increment, not at internal material substeps.
            cells.write_all(&[x[53] as u8, x[55] as u8, y[53] as u8, y[55] as u8])?;
            cells.write_all(&sum.sqrt().to_le_bytes())?;
            cells.write_all(&dot.to_le_bytes())?;
        }
        if id % 128 == 127 {
            cells.flush()?;
            println!("{} regions", id + 1);
        }
    }
    cells.flush()?;
    let mut check = BufWriter::new(File::create_new(out.join("totals.bin"))?);
    for v in totals.iter().flatten().flatten() {
        assert!(v.is_finite());
        check.write_all(&v.to_le_bytes())?;
    }
    check.flush()
}
