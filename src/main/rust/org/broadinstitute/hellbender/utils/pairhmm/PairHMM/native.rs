//! Dispatcher for the original scalar LOGLESS_CACHING implementation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    logless_pairhmm_native::{LoglessPairHMM, Read},
    queryname_sam::exception,
};

pub(crate) fn length(n: usize) -> HtsResult<i32> {
    i32::try_from(n).map_err(|_| {
        exception(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        )
    })
}

/// Both scalar implementations visit reads first, writing an allele-major
/// matrix and the separate read-major array returned by getLogLikelihoodArray.
pub(crate) fn computeMatrix(
    dest: &mut Option<Vec<f64>>,
    alleles: usize,
    reads: usize,
    mut score: impl FnMut(usize, usize) -> HtsResult<f64>,
) -> HtsResult<Vec<Vec<f64>>> {
    let n = length(reads)?.wrapping_mul(length(alleles)?);
    if n < 0 {
        return Err(exception(
            "java.lang.NegativeArraySizeException",
            n.to_string(),
        ));
    }
    let flat = dest.get_or_insert_with(Vec::new);
    flat.clear();
    flat.resize(n as usize, 0.0);
    let mut matrix: Vec<Vec<_>> = (0..alleles).map(|_| Vec::with_capacity(reads)).collect();
    let mut idx = 0;
    for r in 0..reads {
        for (a, row) in matrix.iter_mut().enumerate() {
            let lk = score(a, r)?;
            row.push(lk);
            *flat.get_mut(idx).ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {idx} out of bounds for length {n}"),
                )
            })? = lk;
            idx += 1;
        }
    }
    Ok(matrix)
}

#[derive(Default)]
pub struct PairHMM {
    logless: LoglessPairHMM,
    sizes: Option<(i32, i32)>,
    mLogLikelihoodArray: Option<Vec<f64>>,
}

impl PairHMM {
    pub fn doNotUseTristateCorrection(&mut self) {
        self.logless.doNotUseTristateCorrection();
    }
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        self.logless.initialize(readMaxLength, haplotypeMaxLength)?;
        self.sizes = Some((readMaxLength, haplotypeMaxLength));
        Ok(())
    }
    /// Read-major, as in Java. An empty read list leaves the preceding matrix intact.
    pub fn getLogLikelihoodArray(&self) -> Option<&[f64]> {
        self.mLogLikelihoodArray.as_deref()
    }
    /// Return the allele-major likelihood matrix and retain the flattened result.
    pub fn computeLog10Likelihoods(
        &mut self,
        alleles: &[&[u8]],
        processedReads: &[Read<'_>],
    ) -> HtsResult<Vec<Vec<f64>>> {
        if processedReads.is_empty() {
            return Ok(vec![Vec::new(); alleles.len()]);
        }
        let readMaxLength = length(
            processedReads
                .iter()
                .map(|r| r.bases.len())
                .max()
                .unwrap_or(0),
        )?;
        let haplotypeMaxLength = length(alleles.iter().map(|a| a.len()).max().unwrap_or(0))?;
        if !self
            .sizes
            .is_some_and(|(r, h)| readMaxLength <= r && haplotypeMaxLength <= h)
        {
            self.initialize(readMaxLength, haplotypeMaxLength)?;
        }
        computeMatrix(
            &mut self.mLogLikelihoodArray,
            alleles.len(),
            processedReads.len(),
            |a, r| {
                self.logless.computeReadLikelihoodGivenHaplotypeLog10(
                    alleles[a],
                    processedReads[r],
                    alleles.get(a + 1).copied(),
                )
            },
        )
    }
}
