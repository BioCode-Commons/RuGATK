#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};

/// The MLlib operation is supplied by the execution context. Its V is stored
/// by column, before the transpose in SparkSingularValueDecomposer.
pub trait SparkContext {
    fn computeSVD(
        &self, rows: &[Vec<f64>], numSlices: usize, k: usize, computeU: bool, rCond: f64,
    ) -> HtsResult<SparkFactors>;
}

pub struct SparkFactors {
    pub U: Vec<Vec<f64>>,
    pub s: Vec<f64>,
    pub V: Vec<f64>,
}

pub struct RowMatrix<'a> {
    sc: &'a dyn SparkContext,
    rows: &'a [Vec<f64>],
    numSlices: usize,
}

impl RowMatrix<'_> {
    pub fn numCols(&self) -> usize {
        self.rows[0].len()
    }

    pub fn computeSVD(&self, k: usize, computeU: bool, rCond: f64) -> HtsResult<SparkFactors> {
        self.sc.computeSVD(self.rows, self.numSlices, k, computeU, rCond)
    }
}

pub struct SparkConverter;

impl SparkConverter {
    pub fn convertRealMatrixToSparkRowMatrix<'a>(
        sc: &'a dyn SparkContext, realMat: &'a [Vec<f64>], numSlices: usize,
    ) -> HtsResult<RowMatrix<'a>> {
        let cols = realMat.first().map_or(0, Vec::len);
        if cols == 0 || realMat.iter().any(|row| row.len() != cols) {
            return Err(exception("java.lang.IllegalArgumentException", "Invalid matrix dimensions."));
        }
        if numSlices == 0 {
            return Err(exception("java.lang.IllegalArgumentException", "Positive number of partitions required"));
        }
        Ok(RowMatrix { sc, rows: realMat, numSlices })
    }

    /// GATK takes contiguous chunks of numCols from Matrix.toArray().
    /// Reinterpreting the buffer as ordinary column-major rows changes V.
    pub fn convertSparkMatrixToRealMatrix(
        columnMajorMat: &[f64], numRows: usize, numCols: usize,
    ) -> HtsResult<Vec<Vec<f64>>> {
        if numRows == 0 || numCols == 0 || numRows.checked_mul(numCols) != Some(columnMajorMat.len()) {
            return Err(exception("java.lang.IllegalArgumentException", "Invalid matrix dimensions."));
        }
        Ok(columnMajorMat.chunks_exact(numCols).map(<[f64]>::to_vec).collect())
    }

    pub fn convertSparkRowMatrixToRealMatrix(
        r: Option<Vec<Vec<f64>>>, cachedNumRows: i32,
    ) -> HtsResult<Vec<Vec<f64>>> {
        let mut rows = r.ok_or_else(|| {
            exception("java.lang.IllegalArgumentException", "Input row matrix cannot be null")
        })?;
        let count = if cachedNumRows == -1 { rows.len() } else {
            usize::try_from(cachedNumRows).unwrap_or_default()
        };
        if count > rows.len() {
            return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {} out of bounds for length {}", rows.len(), rows.len())));
        }
        rows.truncate(count);
        let cols = rows.first().map_or(0, Vec::len);
        if cols == 0 || rows.iter().any(|row| row.len() != cols) {
            return Err(exception("java.lang.IllegalArgumentException", "Invalid matrix dimensions."));
        }
        Ok(rows)
    }
}
