//! Dispatcher for the original scalar LOGLESS_CACHING implementation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    n2_memory_pairhmm::State,
    logless_pairhmm_native::{LoglessPairHMM, Read},
    queryname_sam::exception,
};

#[path = "results.rs"]
mod results;
pub(crate) use results::ResultsWriter;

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
    score: impl FnMut(usize, usize) -> HtsResult<f64>,
) -> HtsResult<Vec<Vec<f64>>> {
    computeMatrixAndWrite(Some(dest), alleles, reads, score, |_, _, _| Ok(()))
}

/// Only callers of the public HMM API can inspect getLogLikelihoodArray.
/// The likelihood engine consumes the matrix and optional per-cell text.
pub(crate) enum ScalarOutput<'a> {
    MatrixAndArray,
    MatrixOnly(Option<&'a mut ResultsWriter>),
}

/// Select the observer once per sample. Both scalar models must write
/// each score before computing the next one, including on a partial failure.
pub(crate) fn computeMatrixForReads(
    dest: &mut Option<Vec<f64>>,
    alleles: &[&[u8]],
    reads: &[Read<'_>],
    output: ScalarOutput<'_>,
    score: impl FnMut(usize, usize) -> HtsResult<f64>,
) -> HtsResult<Vec<Vec<f64>>> {
    match output {
        ScalarOutput::MatrixAndArray => computeMatrix(dest, alleles.len(), reads.len(), score),
        ScalarOutput::MatrixOnly(None) => {
            computeMatrixAndWrite(None, alleles.len(), reads.len(), score, |_, _, _| Ok(()))
        }
        ScalarOutput::MatrixOnly(Some(writer)) => {
            computeMatrixAndWrite(None, alleles.len(), reads.len(), score, |a, r, lk| {
                writer.writeToResultsFileIfApplicable(reads[r], alleles[a], lk, a == 0)
            })
        }
    }
}

fn computeMatrixAndWrite(
    dest: Option<&mut Option<Vec<f64>>>,
    alleles: usize,
    reads: usize,
    score: impl FnMut(usize, usize) -> HtsResult<f64>,
    mut write: impl FnMut(usize, usize, f64) -> HtsResult<()>,
) -> HtsResult<Vec<Vec<f64>>> {
    let n = length(reads)?.wrapping_mul(length(alleles)?);
    if n < 0 {
        return Err(exception(
            "java.lang.NegativeArraySizeException",
            n.to_string(),
        ));
    }
    // A positive wrapped Java array size can still fail after some scores.
    // Keep the original indexed stores in that case to preserve both the
    // failure position and any debug lines written before the exception.
    let mut overflow = None;
    let dest = match dest {
        Some(dest) => dest,
        None if reads.checked_mul(alleles) == Some(n as usize) => {
            return computeRows(alleles, reads, score, write);
        }
        None => &mut overflow,
    };
    let flat = dest.get_or_insert_with(Vec::new);
    flat.clear();
    flat.resize(n as usize, 0.0);
    let mut idx = 0;
    computeRows(alleles, reads, score, |a, r, lk| {
        *flat.get_mut(idx).ok_or_else(|| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {idx} out of bounds for length {n}"),
            )
        })? = lk;
        idx += 1;
        write(a, r, lk)
    })
}

fn computeRows(
    alleles: usize,
    reads: usize,
    mut score: impl FnMut(usize, usize) -> HtsResult<f64>,
    mut write: impl FnMut(usize, usize, f64) -> HtsResult<()>,
) -> HtsResult<Vec<Vec<f64>>> {
    let mut matrix: Vec<Vec<_>> = (0..alleles).map(|_| Vec::with_capacity(reads)).collect();
    for r in 0..reads {
        for (a, row) in matrix.iter_mut().enumerate() {
            let lk = score(a, r)?;
            row.push(lk);
            write(a, r, lk)?;
        }
    }
    Ok(matrix)
}

/// Adjacent, equally long haplotypes have identical boundaries for the
/// same read up to their first different base. Keep one column, never a
/// second matrix. The first allele of each read always starts at zero.
#[derive(Default)]
pub(crate) struct PrefixCache {
    boundaries: Vec<usize>,
    column: Vec<State>,
}

#[derive(Default)]
pub(crate) struct Prefix<'a> {
    pub(crate) hapStartIndex: usize,
    pub(crate) nextHapStartIndex: usize,
    pub(crate) column: &'a mut [State],
}

impl PrefixCache {
    pub(crate) fn prepare(&mut self, alleles: &[&[u8]], readMaxLength: usize) {
        self.boundaries.clear();
        self.boundaries.reserve(alleles.len() + 1);
        self.boundaries.push(0);
        let mut start = 0;
        let mut needColumn = false;
        for pair in alleles.windows(2) {
            let (one, two) = (pair[0], pair[1]);
            let shared = if one.len() == two.len() {
                one.iter().zip(two).take_while(|(x, y)| x == y).count()
            } else {
                0
            };
            // A retreat would need a column that was not saved.
            start = if shared < start { 0 } else { shared };
            self.boundaries.push(start);
            needColumn |= start != 0;
        }
        self.boundaries.push(0);
        if needColumn && self.column.len() < readMaxLength {
            self.column.resize(readMaxLength, State::default());
        }
    }

    pub(crate) fn forAllele(&mut self, a: usize) -> Prefix<'_> {
        Prefix {
            hapStartIndex: self.boundaries[a],
            nextHapStartIndex: self.boundaries[a + 1],
            column: &mut self.column,
        }
    }
}

#[derive(Default)]
pub struct PairHMM {
    logless: LoglessPairHMM,
    cache: PrefixCache,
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
        self.computeLog10LikelihoodsWithResults(alleles, processedReads, ScalarOutput::MatrixAndArray)
    }

    pub(crate) fn computeLog10LikelihoodsWithResults(
        &mut self,
        alleles: &[&[u8]],
        processedReads: &[Read<'_>],
        output: ScalarOutput<'_>,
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
        self.cache.prepare(alleles, readMaxLength as usize);
        computeMatrixForReads(
            &mut self.mLogLikelihoodArray,
            alleles,
            processedReads,
            output,
            |a, r| {
                self.logless.computeForAllele(
                    alleles[a],
                    processedReads[r],
                    alleles.get(a + 1).copied(),
                    a == 0,
                    self.cache.forAllele(a),
                )
            },
        )
    }
}
