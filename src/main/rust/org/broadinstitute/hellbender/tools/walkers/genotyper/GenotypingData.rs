//! A ploidy model and its ordered per-read allele likelihoods.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::allele_likelihoods::{GenotypingLikelihoods, MarginalizedLikelihoods};
use crate::allele_list::AlleleRef;
use crate::{
    allele_list::{invalid, AlleleList},
    failure::{Failure, HtsResult},
    ploidy_model::PloidyModel,
    sample_list::{illegal, SampleList, SampleListError, SampleResult, NULL_OBJECT},
};

pub(crate) fn sampleError(e: SampleListError) -> Failure {
    match e {
        SampleListError::IllegalArgumentException(m) => invalid(m),
        SampleListError::NoSuchElementException(m) => {
            Failure(3, format!("java.util.NoSuchElementException: {m}"))
        }
        SampleListError::UnsupportedOperationException(m) => {
            Failure(3, format!("java.lang.UnsupportedOperationException: {m}"))
        }
    }
}

/// The rows may have unused capacity after retainEvidence. Only the first
/// active columns are visible to a genotype likelihood calculator.
#[derive(Clone, Copy)]
pub struct SampleMatrix<'a> {
    pub values: &'a [Vec<f64>],
    #[cfg(feature = "htsjdk-jni")]
    pub evidence: &'a [usize],
    #[cfg(feature = "jvm-free")]
    pub evidenceCount: usize,
}
pub trait ReadLikelihoods: AlleleList {
    fn sampleCount(&self) -> usize;
    fn sampleMatrix(&self, index: usize) -> SampleMatrix<'_>;
}
#[cfg(feature = "htsjdk-jni")]
impl AlleleList for GenotypingLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        &self.alleles
    }
}
#[cfg(feature = "htsjdk-jni")]
impl ReadLikelihoods for GenotypingLikelihoods<'_> {
    fn sampleCount(&self) -> usize {
        self.samples.len()
    }
    fn sampleMatrix(&self, index: usize) -> SampleMatrix<'_> {
        let s = &self.samples[index];
        SampleMatrix {
            values: s.valuesByAllele(),
            evidence: s.sampleEvidence(),
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
impl AlleleList for MarginalizedLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        &self.alleles
    }
}
#[cfg(feature = "htsjdk-jni")]
impl ReadLikelihoods for MarginalizedLikelihoods<'_> {
    fn sampleCount(&self) -> usize {
        self.samples.len()
    }
    fn sampleMatrix(&self, index: usize) -> SampleMatrix<'_> {
        let s = &self.samples[index];
        SampleMatrix {
            values: &s.values,
            evidence: &s.evidence,
        }
    }
}

/// Immutable view of the active evidence widths in the same sample order
/// as the read-likelihood collection. The per-read values are not copied.
#[cfg(feature = "jvm-free")]
pub struct BorrowedReadLikelihoods<'a> {
    pub alleles: &'a [AlleleRef],
    pub matrices: &'a [SampleMatrix<'a>],
}
#[cfg(feature = "jvm-free")]
impl AlleleList for BorrowedReadLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self.alleles
    }
}
#[cfg(feature = "jvm-free")]
impl ReadLikelihoods for BorrowedReadLikelihoods<'_> {
    fn sampleCount(&self) -> usize {
        self.matrices.len()
    }
    fn sampleMatrix(&self, index: usize) -> SampleMatrix<'_> {
        self.matrices[index]
    }
}
pub struct GenotypingData<'a> {
    ploidyModel: &'a dyn PloidyModel,
    likelihoods: &'a dyn ReadLikelihoods,
}
impl<'a> GenotypingData<'a> {
    pub fn new(
        ploidyModel: &'a dyn PloidyModel,
        samples: &dyn SampleList,
        likelihoods: &'a dyn ReadLikelihoods,
    ) -> HtsResult<Self> {
        let count = ploidyModel.numberOfSamples();
        let mismatch = || {
            invalid("sample list are different between ploidy-model and read-likelihood collection, perhaps just the order")
        };
        if count != samples.numberOfSamples() || count as usize != likelihoods.sampleCount() {
            return Err(mismatch());
        }
        for i in 0..count {
            if ploidyModel.getSample(i).map_err(sampleError)?
                != samples.getSample(i).map_err(sampleError)?
            {
                return Err(mismatch());
            }
        }
        Ok(Self {
            ploidyModel,
            likelihoods,
        })
    }
    pub fn ploidyModel(&self) -> &'a dyn PloidyModel {
        self.ploidyModel
    }
    pub fn readLikelihoods(&self) -> &'a dyn ReadLikelihoods {
        self.likelihoods
    }
}
impl SampleList for GenotypingData<'_> {
    fn numberOfSamples(&self) -> i32 {
        self.ploidyModel.numberOfSamples()
    }
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32> {
        self.ploidyModel
            .indexOfSample(Some(sample.ok_or_else(|| illegal(NULL_OBJECT))?))
    }
    fn getSample(&self, index: i32) -> SampleResult<&[u16]> {
        if index < 0 {
            return Err(illegal("sampleIndex"));
        }
        self.ploidyModel.getSample(index)
    }
}
impl AlleleList for GenotypingData<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self.likelihoods.asListOfAlleles()
    }
    fn getAllele(&self, i: i32) -> HtsResult<&AlleleRef> {
        if i < 0 {
            return Err(invalid("index"));
        }
        self.likelihoods.getAllele(i)
    }
}
