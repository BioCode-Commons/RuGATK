//! DepthEvidenceSortMerger.java. Only missing counts may be populated
//! when two sources contribute to the same closed interval.
#![allow(non_snake_case)]
use crate::{
    depth_evidence::DepthEvidence, failure::HtsResult, feature_output_codec::DepthSink,
    feature_sink::FeatureSink, queryname_sam::exception, variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::cmp::Ordering;

pub(crate) struct DepthEvidenceSortMerger {
    dictionary: SAMSequenceDictionary,
    outputSink: DepthSink,
    mergedEvidence: Option<DepthEvidence>,
}

impl DepthEvidenceSortMerger {
    pub(crate) fn new(dictionary: SAMSequenceDictionary, outputSink: DepthSink) -> Self {
        Self { dictionary, outputSink, mergedEvidence: None }
    }

    fn merge(merged: &mut DepthEvidence, evidence: &DepthEvidence) -> HtsResult<()> {
        let previous = merged.getCountsMut();
        if previous.len() != evidence.getCounts().len() {
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                "All DepthEvidence ought to have the same sample list at this point."));
        }
        for (idx,(slot,&value)) in previous.iter_mut().zip(evidence.getCounts()).enumerate() {
            if value == DepthEvidence::MISSING_DATA { continue; }
            if *slot != DepthEvidence::MISSING_DATA {
                return Err(user(format!("Multiple sources for count of sample#{} at {}:{}-{}",
                    idx+1, evidence.getContig(), evidence.getStart(), evidence.getEnd())));
            }
            *slot = value;
        }
        Ok(())
    }
}

impl FeatureSink<DepthEvidence> for DepthEvidenceSortMerger {
    fn write(&mut self, feature: DepthEvidence) -> HtsResult<()> {
        let Some(previous) = self.mergedEvidence.as_mut() else {
            self.mergedEvidence = Some(feature);
            return Ok(());
        };
        let order = if previous.getContig() == feature.getContig() {
            Ordering::Equal
        } else {
            self.dictionary.getSequenceIndex(previous.getContig())
                .cmp(&self.dictionary.getSequenceIndex(feature.getContig()))
        }.then_with(|| previous.getStart().cmp(&feature.getStart()))
            .then_with(|| previous.getEnd().cmp(&feature.getEnd()));
        match order {
            Ordering::Equal => Self::merge(previous, &feature),
            Ordering::Less => self.outputSink.write(std::mem::replace(previous, feature)),
            Ordering::Greater => Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                "features not presented in dictionary order")),
        }
    }

    fn close(mut self) -> HtsResult<()> {
        if let Some(last) = self.mergedEvidence.take() {
            self.outputSink.write(last)?;
        }
        self.outputSink.close()
    }
}
