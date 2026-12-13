fn main() {
    use std::io::Write;
    let bytes = std::fs::read("tenth.bin").unwrap();
    let n = 19320;
    let nz = 861944;
    let mut words = bytes.chunks_exact(8).map(|b| u64::from_le_bytes(b.try_into().unwrap()));
    let row_ptr: Vec<_> = words.by_ref().take(n + 1).map(|v| v as usize).collect();
    let columns: Vec<_> = words.by_ref().take(nz).map(|v| v as usize).collect();
    let diagonal = (0..n).map(|i| {
        row_ptr[i] + columns[row_ptr[i]..row_ptr[i+1]].binary_search(&i).unwrap()
    }).collect();
    let pattern = Arc::new(CsrPattern { n, row_ptr, columns, diagonal });
    let values = words.by_ref().take(nz).map(f64::from_bits).collect();
    let rhs:Vec<_> = words.map(f64::from_bits).collect();
    let matrix = CsrMatrix { pattern, values };
    let options = GmresOptions {
        restart: 500, maximum_iterations: 3000, pivot_tolerance: 1e-14,
        ilut: Some(IlutOptions {drop_tolerance: 0.0001, fill_limit: 400}),
        ilut_after_restarts: Some(3),
    };
    let mut samples=std::io::BufWriter::new(std::fs::File::create_new("samples.csv").unwrap());
    let result=gmres_ilu0_a01_residual_observed(&matrix, &rhs, 1e-10, &options,
        || std::path::Path::new("stop").exists(),
        &mut |i,r| {writeln!(samples,"{i},{r}").unwrap();});
    samples.flush().unwrap();
    match result {
        Ok((x,report))=>{
            let mut out=std::io::BufWriter::new(std::fs::File::create_new("correction.bin").unwrap());
            for y in x {out.write_all(&y.to_le_bytes()).unwrap();}
            out.flush().unwrap();
            println!("ok {} {}",report.iterations,report.true_relative_residual);
        }
        Err(LinearError::IterationLimit{iterations,residual})=>println!("limit {iterations} {residual}"),
        Err(e)=>panic!("{e:?}"),
    }
}
