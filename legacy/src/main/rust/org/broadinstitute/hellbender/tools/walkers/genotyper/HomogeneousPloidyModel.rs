//! Constant ploidy for an ordered sample list.
#![allow(non_snake_case)]
use crate::ploidy_model::PloidyModel;
use crate::sample_list::{illegal, SampleList, SampleResult, NULL_OBJECT};
use crate::utils::validIndex;

pub struct HomogeneousPloidyModel<'a> {
    sampleList: &'a dyn SampleList,
    ploidy: i32,
}
impl<'a> HomogeneousPloidyModel<'a> {
    pub fn new(samples: Option<&'a dyn SampleList>, ploidy: i32) -> SampleResult<Self> {
        let sampleList = samples.ok_or_else(|| illegal(NULL_OBJECT))?;
        if ploidy <= 0 {
            return Err(illegal("does not support negative ploidy"));
        }
        Ok(Self { sampleList, ploidy })
    }
}
impl SampleList for HomogeneousPloidyModel<'_> {
    fn numberOfSamples(&self) -> i32 {
        self.sampleList.numberOfSamples()
    }
    fn getSample(&self, index: i32) -> SampleResult<&[u16]> {
        validIndex(index, self.numberOfSamples())?;
        self.sampleList.getSample(index)
    }
    fn indexOfSample(&self, name: Option<&[u16]>) -> SampleResult<i32> {
        let name = name.ok_or_else(|| illegal(NULL_OBJECT))?;
        self.sampleList.indexOfSample(Some(name))
    }
}
impl PloidyModel for HomogeneousPloidyModel<'_> {
    fn samplePloidy(&self, sampleIndex: i32) -> SampleResult<i32> {
        validIndex(sampleIndex, self.numberOfSamples())?;
        Ok(self.ploidy)
    }
    fn isHomogeneous(&self) -> bool {
        true
    }
    fn totalPloidy(&self) -> i32 {
        self.ploidy.wrapping_mul(self.sampleList.numberOfSamples())
    }
}
