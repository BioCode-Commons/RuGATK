//! Genotype likelihoods, one HTSJDK GenotypeLikelihoods per sample.
#![allow(non_snake_case)]
use crate::allele_list::AlleleRef;
use crate::{
    allele_list::{checked, invalid, AlleleList},
    failure::HtsResult,
    ploidy_model::PloidyModel,
    sample_list::{SampleList, SampleResult},
    utils::validIndex,
};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::GlobalRef as LikelihoodRef;
#[cfg(feature = "jvm-free")]
use ruhtsjdk::htsjdk::variant::variantcontext::GenotypeLikelihoods as LikelihoodRef;

pub struct GenotypingLikelihoods<'a> {
    likelihoods: Vec<LikelihoodRef>,
    ploidyModel: &'a dyn PloidyModel,
    alleles: &'a [AlleleRef],
}
impl<'a> GenotypingLikelihoods<'a> {
    pub fn new(
        alleles: &'a [AlleleRef],
        ploidyModel: &'a dyn PloidyModel,
        likelihoods: Vec<LikelihoodRef>,
    ) -> HtsResult<Self> {
        if ploidyModel.numberOfSamples() as usize != likelihoods.len() {
            return Err(invalid(
                "there must be exactly one likelihood set for each sample",
            ));
        }
        #[cfg(feature = "htsjdk-jni")]
        if likelihoods.iter().any(|g| g.as_obj().is_null()) {
            return Err(invalid("no genotype likelihood is allowed to be null"));
        }
        Ok(Self {
            alleles,
            ploidyModel,
            likelihoods,
        })
    }
    pub fn samplePloidy(&self, i: i32) -> SampleResult<i32> {
        validIndex(i, self.numberOfSamples())?;
        self.ploidyModel.samplePloidy(i)
    }
    pub fn sampleLikelihoods(&self, i: i32) -> HtsResult<&LikelihoodRef> {
        Ok(&self.likelihoods[checked(i, self.likelihoods.len())?])
    }
}
impl SampleList for GenotypingLikelihoods<'_> {
    fn numberOfSamples(&self) -> i32 {
        self.ploidyModel.numberOfSamples()
    }
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32> {
        self.ploidyModel.indexOfSample(sample)
    }
    fn getSample(&self, i: i32) -> SampleResult<&[u16]> {
        self.ploidyModel.getSample(i)
    }
}
impl AlleleList for GenotypingLikelihoods<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self.alleles
    }
}
