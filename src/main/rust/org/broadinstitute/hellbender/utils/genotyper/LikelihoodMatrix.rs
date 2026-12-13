//! Borrowed allele-by-evidence data used by GenotypeLikelihoodCalculator.
#![allow(non_snake_case)]

/// Rows retain the allele order and columns retain the evidence order of the source matrix.
#[derive(Clone, Copy)]
pub struct LikelihoodMatrix<'a> {
    rows: &'a [&'a [f64]],
    evidence_count: i32,
}

impl<'a> LikelihoodMatrix<'a> {
    pub fn new(rows: &'a [&'a [f64]], evidence_count: i32) -> Result<Self, &'static str> {
        let width = usize::try_from(evidence_count).map_err(|_| "negative evidence count")?;
        i32::try_from(rows.len()).map_err(|_| "allele count exceeds Java int range")?;
        if rows.iter().any(|row| row.len() != width) {
            return Err("likelihood matrix row length differs from evidence count");
        }
        Ok(Self {
            rows,
            evidence_count,
        })
    }

    pub fn numberOfAlleles(&self) -> i32 {
        self.rows.len() as i32
    }
    pub fn evidenceCount(&self) -> i32 {
        self.evidence_count
    }
    pub(crate) fn rows(&self) -> &'a [&'a [f64]] {
        self.rows
    }
}
