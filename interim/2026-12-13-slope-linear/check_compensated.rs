//! Read the captured system through the public production CSR and GMRES APIs.
use soil_fem_3d::linalg::{
    CsrMatrix, CsrPattern, GmresOptions, IlutOptions, gmres_ilu0_a01_residual_observed,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

fn main() {
    let raw = std::fs::read("tenth.bin").unwrap();
    let n = 19_320;
    let nz = 861_944;
    assert_eq!(raw.len(), 8 * (2 * n + 1 + 2 * nz));
    let mut words = raw
        .chunks_exact(8)
        .map(|b| u64::from_le_bytes(b.try_into().unwrap()));
    let rows: Vec<_> = words.by_ref().take(n + 1).map(|v| v as usize).collect();
    let cols: Vec<_> = words.by_ref().take(nz).map(|v| v as usize).collect();
    let pattern = CsrPattern::from_connectivity(
        n,
        (0..n).flat_map(|i| {
            cols[rows[i]..rows[i + 1]]
                .iter()
                .filter_map(move |&j| (i < j).then_some(vec![i, j]))
        }),
    )
    .unwrap();
    let mut a = CsrMatrix::zeros(pattern);
    assert_eq!(a.row_ptr(), rows);
    assert_eq!(a.columns(), cols);
    for i in 0..n {
        for &j in &cols[rows[i]..rows[i + 1]] {
            a.add(i, j, f64::from_bits(words.next().unwrap())).unwrap();
        }
    }
    let b: Vec<_> = words.map(f64::from_bits).collect();
    let options = GmresOptions {
        restart: 500,
        maximum_iterations: 3000,
        ilut: Some(IlutOptions {
            drop_tolerance: 0.0001,
            fill_limit: 400,
        }),
        ilut_after_restarts: Some(3),
        compensate_after_restarts: Some(3),
        ..Default::default()
    };
    let mut writer = BufWriter::new(File::create_new("samples.csv").unwrap());
    let (x, report) = gmres_ilu0_a01_residual_observed(
        &a,
        &b,
        1e-10,
        &options,
        || Path::new("stop").exists(),
        &mut |i, v| writeln!(writer, "{i},{v}").unwrap(),
    )
    .unwrap();
    writer.flush().unwrap();
    assert_eq!(report.method, "csr_gmres_ilu0_then_ilut");
    assert_eq!((report.iterations, report.restarts), (1501, 3));
    assert_eq!(
        a.true_residual(&x, &b).unwrap(),
        report.true_relative_residual
    );
    assert!(report.true_relative_residual <= 1e-10);
    let mut out = BufWriter::new(File::create_new("correction.bin").unwrap());
    for v in x {
        out.write_all(&v.to_le_bytes()).unwrap();
    }
    out.flush().unwrap();
}
