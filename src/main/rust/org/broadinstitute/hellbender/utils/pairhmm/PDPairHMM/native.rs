//! Matrix dispatch for the explicitly selected LOGLESS_CACHING implementation.
//! Input qualities are the results of the configured PD input-score imputator.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    logless_pd_pairhmm::{LoglessPDPairHMM, Read},
    partially_determined_haplotype::PartiallyDeterminedHaplotype,
    queryname_sam::exception,
    simple_interval::{Locatable, SimpleInterval},
};

#[derive(Clone, Copy)]
pub struct Allele<'a> {
    pub bases: &'a [u8],
    pub alternateBases: &'a [u8],
    pub maximumExtentOfSiteDeterminedAlleles: &'a SimpleInterval,
}

impl<'a> From<&'a PartiallyDeterminedHaplotype> for Allele<'a> {
    fn from(value: &'a PartiallyDeterminedHaplotype) -> Self {
        Self {
            bases: value.getBases(),
            alternateBases: value.getAlternateBases(),
            maximumExtentOfSiteDeterminedAlleles: value.getMaximumExtentOfSiteDeterminedAlleles(),
        }
    }
}

#[derive(Clone, Copy)]
pub struct ProcessedRead<'a> {
    pub read: Read<'a>,
    /// The original alignment span, before removing soft clips.
    pub originalSpan: Option<&'a SimpleInterval>,
}

pub fn findMaxAlleleLength(alleles: &[Allele<'_>]) -> usize {
    alleles.iter().map(|a| a.bases.len()).max().unwrap_or(0)
}
pub fn findMaxReadLength(reads: &[ProcessedRead<'_>]) -> usize {
    reads.iter().map(|r| r.read.bases.len()).max().unwrap_or(0)
}

#[derive(Default)]
pub struct PDPairHMM {
    logless: LoglessPDPairHMM,
    sizes: Option<(i32, i32)>,
    mLogLikelihoodArray: Option<Vec<f64>>,
}

impl PDPairHMM {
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
        alleles: &[Allele<'_>],
        processedReads: &[ProcessedRead<'_>],
        rangeForReadOverlapToDeterminedBases: i32,
    ) -> HtsResult<Vec<Vec<f64>>> {
        if processedReads.is_empty() {
            return Ok(vec![Vec::new(); alleles.len()]);
        }
        use crate::pairhmm_native::{computeMatrix, length};
        let readMaxLength = length(findMaxReadLength(processedReads))?;
        let haplotypeMaxLength = length(findMaxAlleleLength(alleles))?;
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
                let allele = alleles[a];
                let read = processedReads[r];
                let lk = if rangeForReadOverlapToDeterminedBases < 0
                    || allele
                        .maximumExtentOfSiteDeterminedAlleles
                        .overlapsWithMargin(
                            read.originalSpan.map(|span| span as &dyn Locatable),
                            rangeForReadOverlapToDeterminedBases.wrapping_add(1),
                        )
                        .map_err(|e| exception(e.class, e.message))?
                {
                    // PDPairHMM sets isFirstHaplotype=true inside each read loop,
                    // and never updates it. nextHapStartIndex is always zero.
                    self.logless.computeReadLikelihoodGivenHaplotypeLog10(
                        allele.bases,
                        allele.alternateBases,
                        read.read,
                        true,
                    )?
                } else {
                    f64::NEG_INFINITY
                };
                Ok(lk)
            },
        )
    }
}
