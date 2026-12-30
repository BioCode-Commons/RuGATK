//! Dense MLlib RowMatrix operations needed for GATK's local Spark SVD.
#![allow(non_snake_case)]
#[path = "arpack.rs"]
mod arpack;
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
        // Match Spark 3.5.0 auto selection. Iterative requests keep their
        // requested rank, NCV, tolerance, iteration bound and operator mode.
        let local = n < 100 || (k > n / 2 && n <= 15000);
        let (mut s, mut V) = if local && k >= n / 3 {
            let gram = computeGramianMatrix(rows, n, numSlices);
            rupicard_lapack::dgesdd_left(n, gram)
                .map_err(|message| Failure(3, message.into()))?
        } else {
            let max_iterations = k.checked_mul(3).unwrap_or(usize::MAX).max(300);
            let factors = if local {
                let gram = computeGramianMatrix(rows, n, numSlices);
                arpack::symmetric_eigs(n, k, 1e-10, max_iterations, |x| {
                    let mut y = vec![0.0; n];
                    for j in 0..n {
                        for i in 0..n {
                            y[i] += gram[j * n + i] * x[j];
                        }
                    }
                    Ok(y)
                })
            } else {
                arpack::symmetric_eigs(n, k, 1e-10, max_iterations, |x| {
                    // Spark's distributed mode evaluates A^T(Ax) per
                    // partition without materializing an n-by-n Gramian.
                    let mut total = vec![0.0; n];
                    let mut task = vec![0.0; n];
                    for slice in 0..numSlices {
                        let begin = rows.len() * slice / numSlices;
                        let end = rows.len() * (slice + 1) / numSlices;
                        task.fill(0.0);
                        for row in &rows[begin..end] {
                            let weight = dot(row, x, 0);
                            for (value, &entry) in task.iter_mut().zip(row) {
                                *value += weight * entry;
                            }
                        }
                        for (value, &entry) in total.iter_mut().zip(&task) {
                            *value += entry;
                        }
                    }
                    Ok(total)
                })
            }.map_err(|message| Failure(3, message))?;
            (factors.values, factors.vectors)
        };
        if s.is_empty() || V.len() != n * s.len() {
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
