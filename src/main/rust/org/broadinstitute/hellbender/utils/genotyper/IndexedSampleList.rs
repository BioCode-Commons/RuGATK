//! Immutable sample names in first-observed order.
#![allow(non_snake_case)]
use crate::indexed_set::IndexedSet;
use crate::sample_list::{SampleList, SampleName, SampleResult};

pub struct IndexedSampleList {
    samples: IndexedSet<[u16]>,
}
impl IndexedSampleList {
    pub fn new() -> Self {
        Self {
            samples: IndexedSet::new(0).expect("zero is a valid capacity"),
        }
    }
    pub fn fromCollection(samples: Option<&[Option<SampleName>]>) -> SampleResult<Self> {
        Ok(Self {
            samples: IndexedSet::fromCollection(samples)?,
        })
    }
    pub fn fromArray(samples: Option<&[Option<SampleName>]>) -> SampleResult<Self> {
        Ok(Self {
            samples: IndexedSet::fromArray(samples)?,
        })
    }
}
impl Default for IndexedSampleList {
    fn default() -> Self {
        Self::new()
    }
}
impl SampleList for IndexedSampleList {
    fn numberOfSamples(&self) -> i32 {
        self.samples.size()
    }
    fn indexOfSample(&self, sample: Option<&[u16]>) -> SampleResult<i32> {
        self.samples.indexOf(sample)
    }
    fn getSample(&self, sampleIndex: i32) -> SampleResult<&[u16]> {
        self.samples.get(sampleIndex)
    }
}
