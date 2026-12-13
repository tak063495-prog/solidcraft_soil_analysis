        if refine && cycles >= 3 {
            // Compensated b - Ax on the original rows, then apply the same
            // row equilibration. The stopping test remains unchanged.
            for (i, v) in r.iter_mut().enumerate() {
                let mut hi = rhs[i];
                let mut lo = 0.;
                let mut maximum: f64 = 0.;
                for p in matrix.row_ptr()[i]..matrix.row_ptr()[i + 1] {
                    let a = -matrix.values()[p];
                    let u = x[matrix.columns()[p]];
                    maximum = maximum.max(a.abs());
                    let product = a * u;
                    let sum = hi + product;
                    let z = sum - hi;
                    lo += ((hi - (sum - z)) + (product - z)) + a.mul_add(u, -product);
                    hi = sum;
                }
                *v = (hi + lo) / maximum;
            }
        }
