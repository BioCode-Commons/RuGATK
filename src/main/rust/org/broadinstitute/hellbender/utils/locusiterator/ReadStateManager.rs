//! Collect all reads with the same start before advancing any sample.
#![allow(non_snake_case)]
use crate::{
    alignment_state_machine::AlignmentStateMachine,
    libs_downsampling_info::LIBSDownsamplingInfo,
    locus_iterator_by_state::LocusRead,
    per_sample_read_state_manager::PerSampleReadStateManager,
    reference_types::{Failure, HtsResult},
    sample_partitioner::SamplePartitioner,
};
use jni::JNIEnv;
pub(crate) struct ReadStateManager {
    pub samples: Vec<PerSampleReadStateManager>,
    partitioner: SamplePartitioner,
    pending: Option<(String, i32)>,
}
impl ReadStateManager {
    pub fn new(samples: Vec<Option<String>>, info: LIBSDownsamplingInfo) -> HtsResult<Self> {
        let mut active = Vec::with_capacity(samples.len());
        for _ in &samples {
            active.push(PerSampleReadStateManager::new(info)?);
        }
        Ok(Self {
            samples: active,
            partitioner: SamplePartitioner::new(info, samples)?,
            pending: None,
        })
    }
    pub fn getFirst(&self) -> Option<&AlignmentStateMachine> {
        self.samples.iter().find_map(|s| s.states.first())
    }
    pub fn readStartsAtCurrentPosition(&self, contig: &str, start: i32) -> bool {
        self.pending
            .as_ref()
            .is_some_and(|(name, pos)| *pos == start && name == contig)
    }
    pub fn submitRead(&mut self, env: &mut JNIEnv, read: LocusRead) -> HtsResult<()> {
        if self.samples.is_empty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: samples list must not be empty".into(),
            ));
        }
        if self.pending.is_none() {
            self.pending = Some((read.contig.clone(), read.start));
        }
        self.partitioner.submitRead(env, read)
    }
    pub fn collectPendingReads(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.collectPendingReadsWith(env, &mut |_| {})
    }
    pub(crate) fn collectPendingReadsWith(
        &mut self,
        env: &mut JNIEnv,
        retain: &mut impl FnMut(&std::rc::Rc<LocusRead>),
    ) -> HtsResult<()> {
        if self.pending.take().is_none() {
            return Ok(());
        }
        self.partitioner.doneSubmittingReads();
        for (i, sample) in self.samples.iter_mut().enumerate() {
            let reads = self.partitioner.getReadsForSample(i);
            if reads.is_empty() {
                continue;
            }
            let mut new_states = Vec::with_capacity(reads.len());
            for read in reads {
                let mut state = AlignmentStateMachine::new(read);
                // A read without a reference-consuming CIGAR still belongs to
                // the original read list, even though it makes no pileup.
                retain(state.sharedRead());
                if state.stepForwardOnGenome()?.is_some() {
                    new_states.push(state);
                }
            }
            sample.addStatesAtNextAlignmentStart(env, new_states)?;
        }
        Ok(())
    }
}
