//! One reservoir per sample, sharing the traversal's java.util.Random.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, reservoir_downsampler_native::ReservoirDownsampler,
    utils::newRandomGenerator,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::util::random::Random;

pub(crate) struct SamplePartitioner {
    readsBySample: Vec<ReservoirDownsampler<SAMRecord>>,
    random: Random,
}

impl SamplePartitioner {
    pub(crate) fn new(samples: usize, target: i32) -> Self {
        Self {
            readsBySample: (0..samples).map(|_| ReservoirDownsampler::new(target)).collect(),
            random: newRandomGenerator(),
        }
    }

    pub(crate) fn submitRead(&mut self, sample: usize, read: SAMRecord) -> HtsResult<()> {
        self.readsBySample[sample].submit(read, &mut self.random)
    }

    pub(crate) fn getReadsForSample(&mut self, sample: usize) -> std::vec::Drain<'_, SAMRecord> {
        self.readsBySample[sample].consumeFinalizedItems()
    }
}
