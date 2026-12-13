// Built after the unmodified material and quadrature code in tangent_path.rs.
#[derive(Clone)]
struct Comparison {
    a: [f64; SIZE],
    b: [f64; SIZE],
    difference: f64,
}

fn main() {
    let args: Vec<_> = env::args_os().skip(1).collect();
    assert_eq!(args.len(), 5);
    let left = read(Path::new(&args[0]), 3 * N);
    let right = read(Path::new(&args[1]), 3 * N);
    let grid = read(Path::new(&args[2]), N + 1);
    let directory = Path::new(&args[3]);
    let stop = Path::new(&args[4]);
    assert_eq!(left.len(), right.len());
    let weight: f64 = grid.chunks_exact(N + 1).map(|p| p[0]).sum();
    assert!((weight - 1.).abs() < 1e-10);
    let mut result = vec![
        Comparison {
            a: [0.; SIZE],
            b: [0.; SIZE],
            difference: 0.
        };
        left.len() / (3 * N)
    ];
    for chunk in grid.chunks((N + 1) * 128) {
        if stop.exists() {
            std::process::exit(2);
        }
        let mut pairs: Vec<_> = chunk
            .chunks_exact(N + 1)
            .map(|v| (Point::new(v), Point::new(v)))
            .collect();
        for ((u, v), out) in left
            .chunks_exact(3 * N)
            .zip(right.chunks_exact(3 * N))
            .zip(&mut result)
        {
            for (a, b) in &mut pairs {
                a.step(u, &mut out.a);
                b.step(v, &mut out.b);
                let x = a.state.slip[0] - b.state.slip[0];
                let y = a.state.slip[1] - b.state.slip[1];
                out.difference += a.weight * (x * x + y * y);
            }
        }
    }
    for name in ["left", "right", "difference"] {
        let mut writer =
            BufWriter::new(File::create_new(directory.join(format!("{name}.bin"))).unwrap());
        for row in &result {
            let data: &[f64] = match name {
                "left" => &row.a,
                "right" => &row.b,
                _ => std::slice::from_ref(&row.difference),
            };
            for v in data {
                assert!(v.is_finite());
                writer.write_all(&v.to_le_bytes()).unwrap();
            }
        }
        writer.flush().unwrap();
    }
}
