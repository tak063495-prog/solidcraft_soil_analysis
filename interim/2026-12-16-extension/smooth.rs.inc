// Enclose a proposed quartic slip via the residual of the exact disk projection.
// The 15 lattice values only propose the polynomial. No interpolation error
// estimate or floating point acceptance criterion is used.
fn transform(m: &[[i128; 15]; 15], v: &V, d:i128) -> V {
    std::array::from_fn(|i| m[i].iter().zip(v).map(|(a,b)|a*b).sum::<i128>()/d)
}

// Coefficients of a degree-8 Bernstein product are weighted sums of pairs
// of degree-4 coefficients. The common denominator is choose(8,4) = 70.
fn defect(w:&Slip, z:&Slip, p:&V) -> Option<i128> {
    let p0 = *p.iter().min()?;
    if p0 <= 0 || w.iter().chain(z).chain([p]).flatten().any(|&a| !(0..=1<<58).contains(&a)) {
        return None;
    }
    let mut trial = [0i128;45];
    let mut norm = [0i128;45];
    let mut cross = [0i128;45];
    // Products and every partial sum are bounded by 70 * 17 * 2^116 < 2^127.
    for &(i,j,k,a) in &PAIRS {
        let r2 = 9*p[i]*p[j];
        trial[k] += a*(4*(w[0][i]*w[0][j] + w[1][i]*w[1][j])-r2);
        norm[k] += a*(4*(z[0][i]*z[0][j] + z[1][i]*z[1][j])-r2);
        cross[k] += a*(w[0][i]*z[1][j] - w[1][i]*z[0][j]
                      + w[0][j]*z[1][i] - w[1][j]*z[0][i]);
    }
    if trial.iter().any(|&v| v<0) {return None;}
    // |w| >= R >= 3 p0/2 and w.z >= 0. For e=w/|w|, triangle inequality
    // gives |z-Re| <= ||z|-R| + 2 |z x e|. The arrays enclose
    // 70*4*(|z|^2-R^2) and 70*2*(w x z), respectively.
    let radial=norm.iter().map(|v|v.abs()).max()?;
    let lateral=cross.iter().map(|v|v.abs()).max()?;
    Some(up(radial,70*6*p0)+up(lateral,70*3*p0/2))
}

fn smooth(history:&[Input]) -> Option<(Slip,i128)> {
    let mut s = [[0i128;15];2];
    let mut error=30;
    for [x,y,p] in history {
        let w = [std::array::from_fn(|i|x[i]-s[0][i]),std::array::from_fn(|i|y[i]-s[1][i])];
        if (0..15).any(|i| 4*(w[0][i]*w[0][i]+w[1][i]*w[1][i]) < 9*p[i]*p[i]) {
            return None;
        }
        let u=transform(&EVAL,&w[0],256);
        let v=transform(&EVAL,&w[1],256);
        let r=transform(&EVAL,p,256);
        let mut z=[[0i128;15];2];
        for i in 0..15 {
            let n = verified_root(u[i]*u[i]+v[i]*v[i]);
            if n==0{return None;}
            z[0][i]=3*r[i]*u[i]/(2*n);
            z[1][i]=3*r[i]*v[i]/(2*n);
        }
        z=z.map(|a|transform(&INTERP,&a,36));
        // Projection is nonexpansive in the preceding slip.
        error+=defect(&w,&z,p)?;
        if error>ERROR_CAP {return None;}
        s=[std::array::from_fn(|i|x[i]-z[0][i]),std::array::from_fn(|i|y[i]-z[1][i])];
    }
    Some((s.map(|v|mass_fast(&v)),error))
}
