//! Partition incoming alignments by the sample of the read group.
#![allow(non_snake_case)]
use crate::{
    downsampler::Downsampler,
    libs_downsampling_info::LIBSDownsamplingInfo,
    locus_iterator_by_state::LocusRead,
    pass_through_downsampler::PassThroughDownsampler,
    reference_types::{Failure, HtsResult},
    reservoir_downsampler::{ReservoirDownsampler, ReservoirItems},
};
use jni::JNIEnv;
enum Buffer {
    PassThrough(PassThroughDownsampler<LocusRead>),
    Reservoir(ReservoirDownsampler<LocusRead>),
}
pub(crate) struct SamplePartitioner {
    readsBySample: Vec<(Option<String>, Buffer)>,
}
impl SamplePartitioner {
    pub fn new(info: LIBSDownsamplingInfo, samples: Vec<Option<String>>) -> HtsResult<Self> {
        let mut readsBySample = Vec::with_capacity(samples.len());
        for sample in samples {
            let buf = if info.isPerformDownsampling() {
                Buffer::Reservoir(ReservoirDownsampler::withFewOverflows(
                    info.getToCoverage(),
                    true,
                )?)
            } else {
                Buffer::PassThrough(PassThroughDownsampler::new())
            };
            readsBySample.push((sample, buf));
        }
        Ok(Self { readsBySample })
    }
    pub fn submitRead(&mut self, env: &mut JNIEnv, read: LocusRead) -> HtsResult<()> {
        let Some((_, buf)) = self
            .readsBySample
            .iter_mut()
            .find(|(s, _)| s.as_deref() == read.getSampleName())
        else {
            let name = read.getSampleName().unwrap_or("null");
            return Err(Failure(3,format!("java.lang.IllegalStateException: Offered read with sample name {name} to SamplePartitioner but this sample wasn't provided as one of possible samples at construction")));
        };
        match buf {
            Buffer::PassThrough(items) => items.submit(env, read)?,
            Buffer::Reservoir(r) => r.submit(env, read)?,
        }
        Ok(())
    }
    pub fn doneSubmittingReads(&mut self) {
        for (_, buf) in &mut self.readsBySample {
            match buf {
                Buffer::PassThrough(p) => p.signalEndOfInput(),
                Buffer::Reservoir(r) => r.signalEndOfInput(),
            }
        }
    }
    pub fn getReadsForSample(&mut self, sample: usize) -> ReservoirItems<LocusRead> {
        match &mut self.readsBySample[sample].1 {
            Buffer::PassThrough(items) => ReservoirItems::Array(items.consumeFinalizedItems()),
            Buffer::Reservoir(r) => r.consumeStorage(),
        }
    }
}
