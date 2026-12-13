fn examine(
    id: usize,
    matrix: &CsrMatrix,
    rhs: &[f64],
    x: Vec<f64>,
    tolerance: f64,
) -> LinearResult<Vec<f64>> {
    use std::fs::{File, OpenOptions};
    use std::io::{BufWriter, Write};
    assert_eq!((rhs.len(), matrix.values().len()), (19320, 861944));
    assert_eq!(tolerance, 1e-10);
    let a = System {
        rows: matrix.row_ptr().to_owned(),
        cols: matrix.columns().to_owned(),
        values: matrix.values().to_owned(),
        rhs: rhs.to_owned(),
    };
    let accurate = |v: &[f64]| {
        let r: Vec<_> = (0..rhs.len()).map(|i| a.accurate(i, v)).collect();
        norm(&r) / norm(rhs)
    };
    let file =
        |name: &str| BufWriter::new(File::create_new(format!("probe-{id}-{name}.bin")).unwrap());
    let dump = |name: &str, values: &[f64]| {
        let mut f = file(name);
        for v in values {
            f.write_all(&v.to_le_bytes()).unwrap();
        }
        f.flush().unwrap();
    };
    let mut raw = file("system");
    for &k in a.rows.iter().chain(&a.cols) {
        raw.write_all(&(k as u64).to_le_bytes()).unwrap();
    }
    for v in a.values.iter().chain(&a.rhs) {
        raw.write_all(&v.to_le_bytes()).unwrap();
    }
    raw.flush().unwrap();
    dump("initial", &x);
    let old = matrix.true_residual(&x, rhs)?;
    let old_accurate = accurate(&x);
    let mut next = x.clone();
    let columns = a.columns();
    let mut counts = [0; 4];
    for (s, count) in counts.iter_mut().enumerate() {
        if std::path::Path::new("stop").exists() {
            return Err(LinearError::Cancelled { iterations: 1501 });
        }
        *count = a.sweep(&mut next, &columns, s % 2 == 1);
    }
    let improved = matrix.true_residual(&next, rhs)?;
    let new_accurate = accurate(&next);
    let use_update = improved < old
        && new_accurate < old_accurate
        && improved <= tolerance
        && new_accurate <= tolerance;
    dump("final", &next);
    let mut log = OpenOptions::new()
        .create(true)
        .append(true)
        .open("probes.csv")
        .unwrap();
    writeln!(
        log,
        "{id},{old},{old_accurate},{improved},{new_accurate},{use_update},{},{},{},{}",
        counts[0], counts[1], counts[2], counts[3]
    )
    .unwrap();
    Ok(if use_update { next } else { x })
}
