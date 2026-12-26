//! Downsample incoming reads per alignment start, then level each sample
//! separately. Preserve the two distinct upstream random streams.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    locus_walker_context::{ContextIterator, LocusWalkerContext},
    per_sample_read_state_manager_native::{ActiveState, PerSampleReadStateManager},
    read_walker_native::mapped,
    sample_partitioner_native::SamplePartitioner,
    utils::newRandomDataGenerator,
};
use commons_math::random::Well19937c;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{cell::Cell, rc::Rc};

pub(crate) struct ReadStateManager {
    samples: Vec<PerSampleReadStateManager>,
    partitioner: SamplePartitioner,
    random: Well19937c,
    pending: Option<(i32, i32)>,
}

impl ReadStateManager {
    pub(crate) fn new(samples: usize, target: i32) -> Self {
        Self {
            samples: (0..samples).map(|_| PerSampleReadStateManager::new(target)).collect(),
            partitioner: SamplePartitioner::new(samples, target),
            random: newRandomDataGenerator(),
            pending: None,
        }
    }

    pub(crate) fn submitRead(
        &mut self, read: SAMRecord, contexts: &mut ContextIterator,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if !mapped(&read) {
            return Ok(());
        }
        let current = (
            read.getReferenceIndex().map_err(|e| Failure(3, e.to_string()))?,
            read.getAlignmentStart(),
        );
        if let Some(last) = self.pending {
            if last != current {
                self.collectPendingReads(contexts, emit)?;
                if last.0 != current.0 {
                    for sample in &mut self.samples {
                        sample.clear();
                    }
                }
            }
        }
        self.pending = Some(current);
        self.partitioner.submitRead(contexts.sampleIndex(&read)?, read)
    }

    pub(crate) fn collectPendingReads(
        &mut self, contexts: &mut ContextIterator,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some((_, start)) = self.pending.take() else {
            return Ok(());
        };
        for (sample, manager) in self.samples.iter_mut().enumerate() {
            let reads = self.partitioner.getReadsForSample(sample);
            let mut states = Vec::with_capacity(reads.len());
            for read in reads {
                let end = read.getAlignmentEnd().map_err(|e| Failure(3, e.to_string()))?;
                if end >= start {
                    let lastIncluded = Rc::new(Cell::new(end));
                    contexts.addSampledRead(&read, Some(lastIncluded.clone()), emit)?;
                    states.push(ActiveState { end, lastIncluded });
                }
            }
            manager.addStatesAtNextAlignmentStart(start, states, &mut self.random)?;
        }
        Ok(())
    }
}
