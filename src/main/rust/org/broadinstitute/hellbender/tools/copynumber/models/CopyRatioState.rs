#![allow(non_snake_case)]
use crate::{
    copy_ratio_parameter::CopyRatioParameter::{self, *},
    failure::HtsResult,
    parameter::Parameter,
    parameterized_state::ParameterizedState,
};
use std::ops::{Deref, DerefMut};

#[derive(Clone, Debug)]
pub struct SegmentMeans(pub Vec<f64>);

#[derive(Clone, Debug)]
pub struct OutlierIndicators(Vec<u64>);

impl OutlierIndicators {
    pub fn new(indicators: &[bool]) -> Self {
        let mut words = vec![0; indicators.len().div_ceil(64)];
        for (i, &flag) in indicators.iter().enumerate() {
            if flag {
                words[i / 64] |= 1_u64 << (i % 64);
            }
        }
        Self(words)
    }
    pub fn get(&self, index: usize) -> bool {
        self.0
            .get(index / 64)
            .is_some_and(|word| word & (1_u64 << (index % 64)) != 0)
    }
}

#[derive(Clone)]
pub struct CopyRatioState(ParameterizedState<CopyRatioParameter>);

impl CopyRatioState {
    pub fn new(
        variance: f64,
        outlierProbability: f64,
        segmentMeans: SegmentMeans,
        outlierIndicators: OutlierIndicators,
    ) -> HtsResult<Self> {
        Ok(Self(ParameterizedState::new(vec![
            Parameter::new(VARIANCE, variance),
            Parameter::new(OUTLIER_PROBABILITY, outlierProbability),
            Parameter::new(SEGMENT_MEANS, segmentMeans),
            Parameter::new(OUTLIER_INDICATORS, outlierIndicators),
        ])?))
    }

    pub fn variance(&self) -> f64 {
        *self.0.get(VARIANCE).expect("variance is a double")
    }
    pub fn outlierProbability(&self) -> f64 {
        *self
            .0
            .get(OUTLIER_PROBABILITY)
            .expect("outlier probability is a double")
    }
    pub fn segmentMean(&self, segmentIndex: usize) -> f64 {
        self.0
            .get::<SegmentMeans>(SEGMENT_MEANS)
            .expect("segment means")
            .0[segmentIndex]
    }
    pub fn outlierIndicator(&self, copyRatioIndex: usize) -> bool {
        self.0
            .get::<OutlierIndicators>(OUTLIER_INDICATORS)
            .expect("outlier indicators")
            .get(copyRatioIndex)
    }
}

impl Deref for CopyRatioState {
    type Target = ParameterizedState<CopyRatioParameter>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for CopyRatioState {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
