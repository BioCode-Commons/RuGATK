//! A ploidy model and its ordered per-read allele likelihoods.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::{GenotypingLikelihoods, MarginalizedLikelihoods},
    allele_list::{invalid, AlleleList},
    ploidy_model::PloidyModel,
    reference_types::{Failure, HtsResult},
    sample_list::{illegal, SampleList, SampleListError, SampleResult, NULL_OBJECT},
};
use jni::objects::GlobalRef;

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
/// evidence.len() columns are visible to a genotype likelihood calculator.
pub struct SampleMatrix<'a> {
    pub values: &'a [Vec<f64>],
    pub evidence: &'a [usize],
}
pub trait ReadLikelihoods: AlleleList {
    fn sampleCount(&self) -> usize;
    fn sampleMatrix(&self, index: usize) -> SampleMatrix<'_>;
}
impl AlleleList for GenotypingLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[GlobalRef] {
        &self.alleles
    }
}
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
impl AlleleList for MarginalizedLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[GlobalRef] {
        &self.alleles
    }
}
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
    fn asListOfAlleles(&self) -> &[GlobalRef] {
        self.likelihoods.asListOfAlleles()
    }
    fn getAllele(&self, i: i32) -> HtsResult<&GlobalRef> {
        if i < 0 {
            return Err(invalid("index"));
        }
        self.likelihoods.getAllele(i)
    }
}
