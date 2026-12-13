    use std::io::Write as _;
    use std::sync::atomic::{AtomicUsize, Ordering};
    static SOLVE: AtomicUsize = AtomicUsize::new(0);
    let count = SOLVE.fetch_add(1, Ordering::Relaxed) + 1;
    if count < 10 {
        return gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || false);
    }
    assert_eq!((rhs.len(),matrix.values().len()),(19320,861944));
    if count == 10 {
        let mut out = std::io::BufWriter::new(std::fs::File::create_new("tenth.bin").unwrap());
        for &value in matrix.row_ptr().iter().chain(matrix.columns()) {
            out.write_all(&(value as u64).to_le_bytes()).unwrap();
        }
        for &value in matrix.values().iter().chain(rhs) {
            out.write_all(&value.to_le_bytes()).unwrap();
        }
        out.flush().unwrap();
    }
    let mut log = std::io::BufWriter::new(
        std::fs::File::create_new(format!("solve-{count:02}.csv")).unwrap()
    );
    let result = gmres_ilu0_a01_residual_observed(
        matrix, rhs, tolerance, options, || false, &mut |i, residual| {
            writeln!(log, "{i},{residual}").unwrap();
        },
    );
    log.flush().unwrap();
    result
