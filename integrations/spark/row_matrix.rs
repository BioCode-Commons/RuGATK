//! Dense MLlib RowMatrix operations needed for GATK's local Spark SVD.
#![allow(non_snake_case)]
use crate::{failure::Failure, spark_converter::{SparkContext, SparkFactors}};

// Breeze selects the reduction by the *backing-array offset* of the
// right column and by vector length. Slicing into Rust views loses the
// offset, so keep it explicitly. Never fuse a multiply with its add.
pub(crate) fn dot(x: &[f64], y: &[f64], column: usize) -> f64 {
    let n = x.len();
    if column == 0 && n < 8 {
        let mut sums = [0.0; 2];
        // smallDotProduct_Double assigns terms 6 and 5 directly.
        // Adding to an initial +0.0 instead would discard a negative zero.
        for i in (0..n).rev() {
            let product = x[i] * y[i];
            if i >= 5 {
                sums[i % 2] = product;
            } else {
                sums[i % 2] += product;
            }
        }
        return sums[0] + sums[1];
    }
    if n > 300 {
        // The reference BLAS uses the serial LP64 DDOT order here.
        return x.iter().zip(y).fold(0.0, |acc, (a, b)| acc + a * b);
    }
    let mut sums = [0.0; 8];
    let rem = n % 8;
    for i in 0..rem {
        sums[0] += x[i] * y[i];
    }
    for i in (rem..n).step_by(8) {
        for lane in 0..8 {
            sums[lane] += x[i + lane] * y[i + lane];
        }
    }
    sums[1..].iter().fold(sums[0], |acc, v| acc + v)
}

/// Local execution of the dense MLlib Gramian path using the Rust solver.
pub struct LocalSparkContext;

fn computeGramianMatrix(rows: &[Vec<f64>], n: usize, numSlices: usize) -> Vec<f64> {
    // Spark parallelizes contiguous row ranges. Each task updates only the
    // packed upper triangle with one symmetric rank-one update per row.
    let mut total = vec![0.0; n * (n + 1) / 2];
    let mut task = vec![0.0; total.len()];
    for slice in 0..numSlices {
        let begin = rows.len() * slice / numSlices;
        let end = rows.len() * (slice + 1) / numSlices;
        if begin == end {
            continue;
        }
        task.fill(0.0);
        for row in &rows[begin..end] {
            for (j, &x) in row.iter().enumerate() {
                if x != 0.0 {
                    let start = j * (j + 1) / 2;
                    for (v, &y) in task[start..=start + j].iter_mut().zip(row) {
                        *v += y * x;
                    }
                }
            }
        }
        for (v, &delta) in total.iter_mut().zip(&task) {
            *v += delta;
        }
    }
    let mut gram = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..=j {
            let value = total[j * (j + 1) / 2 + i];
            gram[n * j + i] = value;
            gram[n * i + j] = value;
        }
    }
    gram
}

impl SparkContext for LocalSparkContext {
    fn computeSVD(
        &self, rows: &[Vec<f64>], numSlices: usize, k: usize, computeU: bool, rCond: f64,
    ) -> Result<SparkFactors, Failure> {
        let n = rows.first().map_or(0, Vec::len);
        if numSlices == 0 || rows.len().checked_mul(numSlices).is_none()
            || k == 0 || k > n || rows.iter().any(|r| r.len() != n) {
            return Err(Failure(3, "Invalid RowMatrix dimensions or partition count.".into()));
        }
        if n > 15000 || (n >= 100 && k <= n / 2) || k < n / 3 {
            return Err(Failure(69, "The selected Spark ARPACK strategy is not available.".into()));
        }
        if n > rupicard_lapack::SMLSIZ {
            return Err(Failure(69, "The selected Spark SVD requires DBDSDC divide-and-conquer.".into()));
        }
        let gram = computeGramianMatrix(rows, n, numSlices);
        let (mut s, mut V) = rupicard_lapack::dgesdd_left(n, gram)
            .map_err(|message| Failure(3, message.into()))?;
        if s.len() != n || V.len() != n * n {
            return Err(Failure(3, "Unexpected Gramian decomposition shape.".into()));
        }
        for sigma in &mut s {
            *sigma = sigma.sqrt();
        }
        let threshold = rCond * s[0];
        let retained = s.iter().take(k).take_while(|&&x| x >= threshold).count();
        s.truncate(retained);
        V.truncate(n * retained);
        let mut U = Vec::new();
        if computeU {
            // Divide the loadings before the projection. Dividing each
            // projected dot product afterwards changes the last bits.
            U = vec![vec![0.0; retained]; rows.len()];
            let mut scaled = vec![0.0; n];
            for (j, (column, &sigma)) in V.chunks_exact(n).zip(&s).enumerate() {
                for (out, &entry) in scaled.iter_mut().zip(column) {
                    *out = entry / sigma;
                }
                for (out, row) in U.iter_mut().zip(rows) {
                    out[j] = dot(row, &scaled, j);
                }
            }
        }
        Ok(SparkFactors { U, s, V })
    }
}
