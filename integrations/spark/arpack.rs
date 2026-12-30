//! Symmetric standard-mode implicitly restarted Lanczos, LM/exact shifts.
//! Algorithm references: ARPACK-NG 3.9.1 DSAUP2, DSAITR, DSAPPS,
//! DSGETS, DSCONV; scalar/tridiagonal routines from LAPACK 3.12.1.
//! See ARPACK-LICENSE.txt and LAPACK-LICENSE.txt. Pure Rust, no FFI.
const EPS: f64 = f64::EPSILON * 0.5;

#[derive(Debug)]
pub struct EigenPairs {
    pub values: Vec<f64>,
    pub vectors: Vec<f64>,
    pub iterations: usize,
    pub operations: usize,
}

fn norm(x: &[f64]) -> f64 {
    // LAPACK's scaled Euclidean norm avoids overflow/underflow.
    let mut scale = 0.0_f64;
    let mut ssq = 1.0;
    for a in x.iter().map(|x| x.abs()).filter(|x| *x != 0.0) {
        if scale < a {
            let r = scale / a;
            ssq = 1.0 + ssq * r * r;
            scale = a;
        } else {
            let r = a / scale;
            ssq += r * r;
        }
    }
    scale * ssq.sqrt()
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).fold(0.0, |s, (a, b)| s + a * b)
}
fn scale(from: f64, to: f64, x: &mut [f64]) {
    // Finite positive norm factors in this module. The intermediate passes
    // follow DLASCL, including subnormal vectors on restart.
    let mut from = from;
    let mut to = to;
    let small = f64::MIN_POSITIVE;
    let big = 1.0 / small;
    loop {
        let f1 = from * small;
        let (mul, done) = if f1 == from {
            (to / from, true)
        } else {
            let t1 = to / big;
            if t1 == to {
                (to, true)
            } else if f1.abs() > to.abs() && to != 0.0 {
                from = f1;
                (small, false)
            } else if t1.abs() > from.abs() {
                to = t1;
                (big, false)
            } else {
                (to / from, true)
            }
        };
        for v in x.iter_mut() {
            *v *= mul;
        }
        if done {
            return;
        }
    }
}
fn rotation(f: f64, g: f64) -> (f64, f64, f64) {
    if g == 0.0 {
        return (1.0, 0.0, f);
    }
    if f == 0.0 {
        return (0.0, 1.0_f64.copysign(g), g.abs());
    }
    let low = f.abs().min(g.abs());
    let high = f.abs().max(g.abs());
    let safmin = f64::MIN_POSITIVE;
    let safmax = 1.0 / safmin;
    if low > safmin.sqrt() && high < (safmax / 2.0).sqrt() {
        let d = (f * f + g * g).sqrt();
        let r = d.copysign(f);
        return (f.abs() / d, g / r, r);
    }
    let u = high.clamp(safmin, safmax);
    let fs = f / u;
    let gs = g / u;
    let d = (fs * fs + gs * gs).sqrt();
    let r = d.copysign(f);
    (fs.abs() / d, gs / r, r * u)
}
fn eigen2(a: f64, b: f64, c: f64) -> (f64, f64, f64, f64) {
    let sm = a + c;
    let df = a - c;
    let adf = df.abs();
    let tb = b + b;
    let ab = tb.abs();
    let (acmx, acmn) = if a.abs() > c.abs() { (a, c) } else { (c, a) };
    let rt = if adf > ab {
        adf * (1.0 + (ab / adf) * (ab / adf)).sqrt()
    } else if adf < ab {
        ab * (1.0 + (adf / ab) * (adf / ab)).sqrt()
    } else {
        ab * 2.0_f64.sqrt()
    };
    let (rt1, rt2, sgn1) = if sm < 0.0 {
        let t = 0.5 * (sm - rt);
        (t, (acmx / t) * acmn - (b / t) * b, -1)
    } else if sm > 0.0 {
        let t = 0.5 * (sm + rt);
        (t, (acmx / t) * acmn - (b / t) * b, 1)
    } else {
        (0.5 * rt, -0.5 * rt, 1)
    };
    let (cs, sgn2) = if df >= 0.0 {
        (df + rt, 1)
    } else {
        (df - rt, -1)
    };
    let (mut c1, mut s1) = if cs.abs() > ab {
        let ct = -tb / cs;
        let s = 1.0 / (1.0 + ct * ct).sqrt();
        (ct * s, s)
    } else if ab == 0.0 {
        (1.0, 0.0)
    } else {
        let tn = -cs / tb;
        let c = 1.0 / (1.0 + tn * tn).sqrt();
        (c, tn * c)
    };
    if sgn1 == sgn2 {
        let t = c1;
        c1 = -s1;
        s1 = t;
    }
    (rt1, rt2, c1, s1)
}
fn rotate_columns(z: &mut [f64], n: usize, j: usize, c: f64, s: f64) {
    for i in 0..n {
        let a = z[j * n + i];
        let b = z[(j + 1) * n + i];
        z[(j + 1) * n + i] = c * b - s * a;
        z[j * n + i] = s * b + c * a;
    }
}

/// DSTEQR/DSTQRB tridiagonal QL/QR iteration, retaining all vectors.
fn tridiagonal(mut d: Vec<f64>, mut e: Vec<f64>) -> Result<(Vec<f64>, Vec<f64>), String> {
    let n = d.len();
    let mut z = vec![0.0; n * n];
    for i in 0..n {
        z[i * (n + 1)] = 1.0;
    }
    if n <= 1 {
        return Ok((d, z));
    }
    let eps2 = EPS * EPS;
    let safmin = f64::MIN_POSITIVE;
    let upper = (1.0 / safmin).sqrt() / 3.0;
    let lower = safmin.sqrt() / eps2;
    let mut total = 0;
    let mut first = 0;
    while first < n {
        if first > 0 {
            e[first - 1] = 0.0;
        }
        let mut end = n - 1;
        for m in first..n - 1 {
            if e[m] == 0.0 || e[m].abs() <= d[m].abs().sqrt() * d[m + 1].abs().sqrt() * EPS {
                e[m] = 0.0;
                end = m;
                break;
            }
        }
        let begin = first;
        first = end + 1;
        if begin == end {
            continue;
        }
        let anorm = (begin..=end)
            .map(|j| {
                d[j].abs()
                    + if j > begin { e[j - 1].abs() } else { 0.0 }
                    + if j < end { e[j].abs() } else { 0.0 }
            })
            .fold(0.0_f64, f64::max);
        if anorm == 0.0 {
            continue;
        }
        let scaled = anorm.clamp(lower, upper);
        if scaled != anorm {
            scale(anorm, scaled, &mut d[begin..=end]);
            scale(anorm, scaled, &mut e[begin..end]);
        }
        if d[end].abs() >= d[begin].abs() {
            let mut l = begin;
            while l <= end {
                let mut m = end;
                for j in l..end {
                    if e[j] * e[j] <= (eps2 * d[j].abs()) * d[j + 1].abs() + safmin {
                        m = j;
                        break;
                    }
                }
                if m < end {
                    e[m] = 0.0;
                }
                let p0 = d[l];
                if m == l {
                    l += 1;
                    continue;
                }
                if m == l + 1 {
                    let (a, b, c, s) = eigen2(d[l], e[l], d[l + 1]);
                    d[l] = a;
                    d[l + 1] = b;
                    e[l] = 0.0;
                    rotate_columns(&mut z, n, l, c, s);
                    l += 2;
                    continue;
                }
                if total >= 30 * n {
                    return Err("Tridiagonal QL/QR failed to converge.".into());
                }
                total += 1;
                let mut g = (d[l + 1] - p0) / (2.0 * e[l]);
                let r = g.hypot(1.0);
                g = d[m] - p0 + e[l] / (g + r.copysign(g));
                let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
                for j in (l..m).rev() {
                    let f = s * e[j];
                    let b = c * e[j];
                    let (cc, ss, r) = rotation(g, f);
                    c = cc;
                    s = ss;
                    if j != m - 1 {
                        e[j + 1] = r;
                    }
                    g = d[j + 1] - p;
                    let r = (d[j] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[j + 1] = g + p;
                    g = c * r - b;
                    rotate_columns(&mut z, n, j, c, -s);
                }
                d[l] -= p;
                e[l] = g;
            }
        } else {
            let mut l = end as isize;
            while l >= begin as isize {
                let lu = l as usize;
                let mut m = begin;
                for j in ((begin + 1)..=lu).rev() {
                    if e[j - 1] * e[j - 1] <= (eps2 * d[j].abs()) * d[j - 1].abs() + safmin {
                        m = j;
                        break;
                    }
                }
                if m > begin {
                    e[m - 1] = 0.0;
                }
                let p0 = d[lu];
                if m == lu {
                    l -= 1;
                    continue;
                }
                if m + 1 == lu {
                    let (a, b, c, s) = eigen2(d[lu - 1], e[lu - 1], d[lu]);
                    d[lu - 1] = a;
                    d[lu] = b;
                    e[lu - 1] = 0.0;
                    rotate_columns(&mut z, n, lu - 1, c, s);
                    l -= 2;
                    continue;
                }
                if total >= 30 * n {
                    return Err("Tridiagonal QL/QR failed to converge.".into());
                }
                total += 1;
                let mut g = (d[lu - 1] - p0) / (2.0 * e[lu - 1]);
                let r = g.hypot(1.0);
                g = d[m] - p0 + e[lu - 1] / (g + r.copysign(g));
                let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
                for j in m..lu {
                    let f = s * e[j];
                    let b = c * e[j];
                    let (cc, ss, r) = rotation(g, f);
                    c = cc;
                    s = ss;
                    if j != m {
                        e[j - 1] = r;
                    }
                    g = d[j] - p;
                    let r = (d[j + 1] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[j] = g + p;
                    g = c * r - b;
                    rotate_columns(&mut z, n, j, c, s);
                }
                d[lu] -= p;
                e[lu - 1] = g;
            }
        }
        if scaled != anorm {
            scale(scaled, anorm, &mut d[begin..=end]);
            scale(scaled, anorm, &mut e[begin..end]);
        }
    }
    for i in 0..n - 1 {
        let mut k = i;
        for j in i + 1..n {
            if d[j] < d[k] {
                k = j;
            }
        }
        if k != i {
            d.swap(i, k);
            for r in 0..n {
                z.swap(i * n + r, k * n + r);
            }
        }
    }
    Ok((d, z))
}

struct Random(u64);
impl Random {
    fn new() -> Self {
        Self((1 << 36) + (3 << 24) + (5 << 12) + 7)
    }
    fn fill(&mut self, x: &mut [f64]) {
        for a in x {
            self.0 = self.0.wrapping_mul(33952834046453) & ((1 << 48) - 1);
            *a = 2.0 * (self.0 as f64 / (1_u64 << 48) as f64) - 1.0;
        }
    }
}
fn orthogonalize(v: &[f64], n: usize, cols: usize, r: &mut [f64]) -> Vec<f64> {
    let coefficients: Vec<_> = (0..cols).map(|j| dot(&v[j * n..(j + 1) * n], r)).collect();
    for j in 0..cols {
        let c = coefficients[j];
        for i in 0..n {
            r[i] -= c * v[j * n + i];
        }
    }
    coefficients
}
fn initial<F>(
    n: usize,
    cols: usize,
    v: &[f64],
    rng: &mut Random,
    _mul: &mut F,
    _operations: &mut usize,
) -> Result<Vec<f64>, String>
where
    F: FnMut(&[f64]) -> Result<Vec<f64>, String>,
{
    for _attempt in 0..3 {
        let mut r = vec![0.0; n];
        rng.fill(&mut r);
        // GATK4.7 uses the older F2J DGETV0: standard mode I starts
        // with DLARNV directly. The initial OP*x is only for mode G.
        if r.len() != n || r.iter().any(|x| !x.is_finite()) {
            return Err("Invalid matrix-vector result.".into());
        }
        if cols == 0 {
            return Ok(r);
        }
        let mut old = norm(&r);
        for _ in 0..6 {
            orthogonalize(v, n, cols, &mut r);
            let new = norm(&r);
            if new > 0.717 * old {
                return Ok(r);
            }
            old = new;
        }
    }
    Err("ARPACK could not generate a restarted starting vector.".into())
}

fn extend<F>(
    n: usize,
    from: usize,
    to: usize,
    v: &mut [f64],
    d: &mut [f64],
    e: &mut [f64],
    r: &mut Vec<f64>,
    rng: &mut Random,
    mul: &mut F,
    operations: &mut usize,
) -> Result<(), String>
where
    F: FnMut(&[f64]) -> Result<Vec<f64>, String>,
{
    for j in from..to {
        let mut rn = norm(r);
        let mut restarted = false;
        if rn == 0.0 {
            *r = initial(n, j, v, rng, mul, operations)?;
            rn = norm(r);
            restarted = true;
        }
        if rn == 0.0 || !rn.is_finite() {
            return Err("ARPACK starting vector is zero or non-finite.".into());
        }
        v[j * n..(j + 1) * n].copy_from_slice(r);
        scale(rn, 1.0, &mut v[j * n..(j + 1) * n]);
        *r = mul(&v[j * n..(j + 1) * n])?;
        *operations += 1;
        if r.len() != n || r.iter().any(|x| !x.is_finite()) {
            return Err("Invalid matrix-vector result.".into());
        }
        let wn = norm(r);
        let c = orthogonalize(v, n, j + 1, r);
        d[j] = c[j];
        e[j] = if j == 0 || restarted { 0.0 } else { rn };
        let mut rn = norm(r);
        if rn <= 0.717 * wn {
            for iteration in 0..2 {
                let c = orthogonalize(v, n, j + 1, r);
                d[j] += c[j];
                let next = norm(r);
                if next > 0.717 * rn {
                    break;
                }
                rn = next;
                if iteration == 1 {
                    r.fill(0.0);
                }
            }
        }
    }
    Ok(())
}

/// ARPACK DSORTR Shell sort, retaining the paired values.
fn sort_pair(x: &mut [f64], y: &mut [f64], abs: bool, descending: bool) {
    let n = x.len();
    let mut gap = n / 2;
    while gap > 0 {
        for i in gap..n {
            let mut j = i - gap;
            loop {
                let a = if abs { x[j].abs() } else { x[j] };
                let b = if abs { x[j + gap].abs() } else { x[j + gap] };
                if if descending { a < b } else { a > b } {
                    x.swap(j, j + gap);
                    y.swap(j, j + gap);
                } else {
                    break;
                }
                if j < gap {
                    break;
                }
                j -= gap;
            }
        }
        gap /= 2;
    }
}
fn select_shifts(values: &mut [f64], bounds: &mut [f64], keep: usize) {
    sort_pair(values, bounds, true, false);
    let shifts = values.len() - keep;
    sort_pair(&mut bounds[..shifts], &mut values[..shifts], true, true);
}

fn apply_shifts(
    n: usize,
    keep: usize,
    shifts: &[f64],
    v: &mut [f64],
    d: &mut [f64],
    e: &mut [f64],
    r: &mut [f64],
) {
    let m = d.len();
    let mut q = vec![0.0; m * m];
    for i in 0..m {
        q[i * (m + 1)] = 1.0;
    }
    let mut top = 0;
    for (jj, &shift) in shifts.iter().enumerate() {
        let mut start = top;
        loop {
            let mut end = m - 1;
            for i in start..m - 1 {
                let big = d[i].abs() + d[i + 1].abs();
                if e[i + 1] <= EPS * big {
                    e[i + 1] = 0.0;
                    end = i;
                    break;
                }
            }
            if start < end {
                let (mut c, mut s, _) = rotation(d[start] - shift, e[start + 1]);
                for i in start..end {
                    if i > start {
                        let f = e[i];
                        let g = s * e[i + 1];
                        e[i + 1] *= c;
                        let (cc, ss, mut rr) = rotation(f, g);
                        c = cc;
                        s = ss;
                        if rr < 0.0 {
                            rr = -rr;
                            c = -c;
                            s = -s;
                        }
                        e[i] = rr;
                    }
                    let a1 = c * d[i] + s * e[i + 1];
                    let a2 = c * e[i + 1] + s * d[i + 1];
                    let a3 = c * e[i + 1] - s * d[i];
                    let a4 = c * d[i + 1] - s * e[i + 1];
                    d[i] = c * a1 + s * a2;
                    d[i + 1] = c * a4 - s * a3;
                    e[i + 1] = c * a3 + s * a4;
                    for j in 0..(i + jj + 2).min(m) {
                        let a = c * q[i * m + j] + s * q[(i + 1) * m + j];
                        q[(i + 1) * m + j] = -s * q[i * m + j] + c * q[(i + 1) * m + j];
                        q[i * m + j] = a;
                    }
                }
            }
            if e[end] < 0.0 {
                e[end] = -e[end];
                for j in 0..m {
                    q[end * m + j] = -q[end * m + j];
                }
            }
            if end == m - 1 {
                break;
            }
            start = end + 1;
        }
        while top < m - 1 && e[top + 1] <= 0.0 {
            top += 1;
        }
    }
    for i in top..m - 1 {
        if e[i + 1] <= EPS * (d[i].abs() + d[i + 1].abs()) {
            e[i + 1] = 0.0;
        }
    }
    let mut next = vec![0.0; n];
    if e[keep] > 0.0 {
        for j in 0..m {
            let c = q[keep * m + j];
            for i in 0..n {
                next[i] += v[j * n + i] * c;
            }
        }
    }
    // The backward update follows DSAPPS's bandwidth restriction and
    // avoids overwriting source columns before their last use.
    for i in 0..keep {
        let mut col = vec![0.0; n];
        let qcol = keep - 1 - i;
        for j in 0..m - i {
            let c = q[qcol * m + j];
            for row in 0..n {
                col[row] += v[j * n + row] * c;
            }
        }
        v[(m - 1 - i) * n..(m - i) * n].copy_from_slice(&col);
    }
    let shift = m - keep;
    for j in 0..keep {
        v.copy_within((shift + j) * n..(shift + j + 1) * n, j * n);
    }
    if e[keep] > 0.0 {
        v[keep * n..(keep + 1) * n].copy_from_slice(&next);
    }
    let sigma = q[(keep - 1) * m + m - 1];
    for i in 0..n {
        r[i] *= sigma;
        if e[keep] > 0.0 {
            r[i] += e[keep] * next[i];
        }
    }
}

pub fn symmetric_eigs<F>(
    n: usize,
    k: usize,
    tol: f64,
    max_iterations: usize,
    mut mul: F,
) -> Result<EigenPairs, String>
where
    F: FnMut(&[f64]) -> Result<Vec<f64>, String>,
{
    if k == 0 || k >= n || tol <= 0.0 || !tol.is_finite() || max_iterations == 0 {
        return Err("Invalid ARPACK dimensions/tolerance/iteration limit.".into());
    }
    let m = (2 * k).min(n);
    if n.checked_mul(m).is_none_or(|x| x > i32::MAX as usize)
        || m.checked_mul(m + 8).is_none_or(|x| x > i32::MAX as usize)
    {
        return Err("ARPACK work dimensions exceed integer range.".into());
    }
    let mut v = vec![0.0; n * m];
    let mut d = vec![0.0; m];
    let mut e = vec![0.0; m];
    let mut rng = Random::new();
    let mut operations = 0;
    let mut r = initial(n, 0, &v, &mut rng, &mut mul, &mut operations)?;
    if norm(&r) == 0.0 {
        return Err("ARPACK starting vector is zero.".into());
    }
    extend(
        n,
        0,
        k,
        &mut v,
        &mut d,
        &mut e,
        &mut r,
        &mut rng,
        &mut mul,
        &mut operations,
    )?;
    let mut keep = k;
    let eps23 = EPS.powf(2.0 / 3.0);
    for iteration in 1..=max_iterations + 1 {
        extend(
            n,
            keep,
            m,
            &mut v,
            &mut d,
            &mut e,
            &mut r,
            &mut rng,
            &mut mul,
            &mut operations,
        )?;
        let (raw_values, q) = tridiagonal(d.clone(), e[1..].to_vec())?;
        let rn = norm(&r);
        let mut values = raw_values.clone();
        let mut bounds: Vec<_> = (0..m).map(|j| rn * q[j * m + m - 1].abs()).collect();
        keep = k;
        select_shifts(&mut values, &mut bounds, keep);
        let converged = (m - k..m)
            .filter(|&j| bounds[j] <= tol * eps23.max(values[j].abs()))
            .count();
        let zero_unwanted = bounds[..m - k].iter().filter(|&&b| b == 0.0).count();
        keep += zero_unwanted;
        if converged >= k {
            let mut indices: Vec<_> = (0..m).collect();
            indices.sort_by(|&a, &b| raw_values[b].abs().total_cmp(&raw_values[a].abs()));
            indices.truncate(k);
            indices.sort_by(|&a, &b| raw_values[b].total_cmp(&raw_values[a]));
            let mut vectors = vec![0.0; n * k];
            let mut result = Vec::with_capacity(k);
            for (col, &j) in indices.iter().enumerate() {
                result.push(raw_values[j]);
                for basis in 0..m {
                    let c = q[j * m + basis];
                    for row in 0..n {
                        vectors[col * n + row] += v[basis * n + row] * c;
                    }
                }
            }
            return Ok(EigenPairs {
                values: result,
                vectors,
                iterations: iteration,
                operations,
            });
        }
        if iteration > max_iterations {
            return Err(format!(
                "ARPACK maximum iterations reached ({max_iterations}); converged {converged}/{k}."
            ));
        }
        if keep == m {
            return Err(format!(
                "ARPACK no shifts could be applied; converged {converged}/{k}."
            ));
        }
        let before = keep;
        keep += converged.min((m - keep) / 2);
        if keep == 1 && m >= 6 {
            keep = m / 2;
        } else if keep == 1 && m > 2 {
            keep = 2;
        }
        if keep > before {
            select_shifts(&mut values, &mut bounds, keep);
        }
        apply_shifts(n, keep, &values[..m - keep], &mut v, &mut d, &mut e, &mut r);
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tridiagonal_vectors_match_analytic_spectrum() {
        for n in [2, 3, 9, 26, 52] {
            let (d, z) = tridiagonal(vec![3.0; n], vec![1.0; n - 1]).expect("Toeplitz eigensolver");
            for j in 0..n {
                let want =
                    3.0 - 2.0 * (((j + 1) as f64 * std::f64::consts::PI) / (n + 1) as f64).cos();
                assert!((d[j] - want).abs() < 100.0 * n as f64 * f64::EPSILON);
                for i in 0..n {
                    let mut value = 3.0 * z[j * n + i];
                    if i > 0 {
                        value += z[j * n + i - 1];
                    }
                    if i + 1 < n {
                        value += z[j * n + i + 1];
                    }
                    assert!((value - d[j] * z[j * n + i]).abs() < 1e-12);
                }
            }
        }
    }
    #[test]
    fn implicit_restart_and_iteration_limit_are_real() {
        let n = 9;
        let solve = |max| {
            symmetric_eigs(n, 1, 1e-10, max, |x| {
                Ok(x.iter()
                    .enumerate()
                    .map(|(i, x)| x * (i + 1) as f64)
                    .collect())
            })
        };
        let p = solve(300).expect("largest diagonal eigenvalue");
        assert!(p.iterations > 1);
        assert!((p.values[0] - 9.0).abs() < 1e-12);
        assert!(
            solve(1)
                .expect_err("must report iteration limit")
                .contains("maximum iterations")
        );
    }
    #[test]
    fn large_operator_uses_lanczos_workspace() {
        // The n > 15000 strategy must not allocate an n-by-n Gramian.
        let n = 15001;
        let p = symmetric_eigs(n, 2, 1e-10, 300, |x| {
            Ok(x.iter()
                .enumerate()
                .map(|(i, x)| {
                    x * if i == 0 {
                        3.0
                    } else if i == 1 {
                        2.0
                    } else {
                        1.0
                    }
                })
                .collect())
        })
        .expect("operator-only diagonal problem");
        assert_eq!(p.vectors.len(), n * 2);
        assert!((p.values[0] - 3.0).abs() < 1e-12);
        assert!((p.values[1] - 2.0).abs() < 1e-12);
    }
    #[test]
    fn zero_operator_is_finite_and_invalid_dimensions_are_rejected() {
        let zero = symmetric_eigs(9, 1, 1e-10, 300, |_| Ok(vec![0.0; 9])).expect("zero spectrum");
        assert_eq!(zero.values, vec![0.0]);
        assert!(zero.vectors.iter().all(|x| x.is_finite()));
        assert!(symmetric_eigs(9, 9, 1e-10, 300, |x| Ok(x.to_vec())).is_err());
    }
}
