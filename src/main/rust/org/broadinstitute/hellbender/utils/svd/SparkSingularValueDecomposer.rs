#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, simple_svd::SimpleSVD,
    singular_value_decomposer::SingularValueDecomposer,
    spark_converter::{SparkContext, SparkConverter, SparkFactors},
};

pub struct SparkSingularValueDecomposer<'a> {
    sc: &'a dyn SparkContext,
}

impl<'a> SparkSingularValueDecomposer<'a> {
    const EPS: f64 = 1.0e-32;
    const NUM_SLICES: usize = 60;

    pub fn new(sc: Option<&'a dyn SparkContext>) -> HtsResult<Self> {
        let sc = sc.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException",
                      "Cannot perform Spark MLLib SVD using a null JavaSparkContext.")
        })?;
        Ok(Self { sc })
    }

    fn invertSVWithTolerance(sv: f64, tol: f64) -> f64 {
        if sv <= tol { 0.0 } else { 1.0 / sv }
    }
}

impl SingularValueDecomposer for SparkSingularValueDecomposer<'_> {
    fn createSVD(&self, realMat: Option<&[Vec<f64>]>) -> HtsResult<SimpleSVD> {
        let realMat = realMat.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException", "Cannot perform Spark MLLib SVD on a null matrix.")
        })?;
        let mat = SparkConverter::convertRealMatrixToSparkRowMatrix(self.sc, realMat, Self::NUM_SLICES)?;
        let n = mat.numCols();
        let m = realMat.len();
        let cached = i32::try_from(m).map_err(|_| {
            exception("java.lang.IllegalArgumentException", "Too many rows.")
        })?;
        let SparkFactors { U, s, V } = mat.computeSVD(n, true, 1.0e-9)?;
        let rank = s.len();
        let uReal = SparkConverter::convertSparkRowMatrixToRealMatrix(Some(U), cached)?;
        if rank == 0 || rank > n || n.checked_mul(rank) != Some(V.len()) || uReal[0].len() != rank {
            return Err(exception("java.lang.IllegalArgumentException", "Inconsistent SVD dimensions."));
        }
        // V().transpose().toArray() stores one row of V per contiguous block.
        // The GATK conversion and the Spark multiplication use different views.
        let mut v = Vec::with_capacity(V.len());
        for i in 0..n {
            v.extend(V.chunks_exact(n).map(|column| column[i]));
        }
        let vReal = SparkConverter::convertSparkMatrixToRealMatrix(&v, rank, n)?;

        let mut sums = vec![0.0; n];
        for row in realMat {
            for (sum, entry) in sums.iter_mut().zip(row) {
                *sum += entry.abs();
            }
        }
        let mut norm = 0.0_f64;
        for sum in sums {
            if sum.is_nan() || sum > norm { norm = sum; }
        }
        let tolerance = m.max(n) as f64 * norm * Self::EPS;
        let invS: Vec<_> = s.iter().map(|&sv| Self::invertSVWithTolerance(sv, tolerance)).collect();

        // Evaluate (U * diag(invS)) * V' in that order. Write directly into
        // the transposed destination to avoid materializing a second m by n matrix.
        let mut pinv = vec![vec![0.0; m]; n];
        let mut scaled = vec![0.0; rank];
        for (i, row) in uReal.iter().enumerate() {
            if row.iter().all(|x| x.is_finite()) {
                for ((out, x), inv) in scaled.iter_mut().zip(row).zip(&invS) {
                    *out = 0.0 + x * inv;
                }
            } else {
                // Off-diagonal zeros contribute NaN for infinite or NaN input.
                let mut diagonal = vec![0.0; rank];
                for (j, out) in scaled.iter_mut().enumerate() {
                    diagonal[j] = invS[j];
                    *out = crate::spark_row_matrix::dot(row, &diagonal, j);
                    diagonal[j] = 0.0;
                }
            }
            for (j, (dest, col)) in pinv.iter_mut().zip(v.chunks_exact(rank)).enumerate() {
                dest[i] = crate::spark_row_matrix::dot(&scaled, col, j);
            }
        }
        Ok(SimpleSVD::new(uReal, s, vReal, pinv))
    }
}
