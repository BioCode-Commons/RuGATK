//! A ploidy per sample, copied in the same sample order as the Java constructor.
#![allow(non_snake_case)]
use crate::ploidy_model::PloidyModel;
use crate::sample_list::{illegal, SampleList, SampleResult, NULL_OBJECT};
use crate::utils::validIndex;

pub struct HeterogeneousPloidyModel<'a> {
    sampleList: &'a dyn SampleList,
    ploidies: Vec<i32>,
    ploidySum: i32,
    isHomogeneous: bool,
}
impl<'a> HeterogeneousPloidyModel<'a> {
    pub fn new(
        samples: Option<&'a dyn SampleList>,
        ploidies: Option<&[i32]>,
    ) -> SampleResult<Self> {
        let sampleList = samples.ok_or_else(|| illegal("the sample list cannot be null"))?;
        let ploidies = ploidies
            .ok_or_else(|| illegal("the ploidies cannot be null"))?
            .to_vec();
        if sampleList.numberOfSamples() as i64 != ploidies.len() as i64 {
            return Err(illegal("sample-list and ploidy array length must match"));
        }
        if ploidies.iter().any(|&p| p < 0) {
            return Err(illegal("no ploidy can be less than 0"));
        }
        let ploidySum = ploidies.iter().map(|&p| i64::from(p)).sum::<i64>() as i32;
        let isHomogeneous = ploidies.is_empty() || ploidies.iter().all(|p| *p == ploidies[0]);
        Ok(Self {
            sampleList,
            ploidies,
            ploidySum,
            isHomogeneous,
        })
    }
}
impl SampleList for HeterogeneousPloidyModel<'_> {
    fn numberOfSamples(&self) -> i32 {
        self.ploidies.len() as i32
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
impl PloidyModel for HeterogeneousPloidyModel<'_> {
    fn samplePloidy(&self, sampleIndex: i32) -> SampleResult<i32> {
        let i = validIndex(sampleIndex, self.numberOfSamples())?;
        Ok(self.ploidies[i as usize])
    }
    fn isHomogeneous(&self) -> bool {
        self.isHomogeneous
    }
    fn totalPloidy(&self) -> i32 {
        self.ploidySum
    }
}
