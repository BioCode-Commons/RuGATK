//! Two adjacent blocks of fragment-size observations per library.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, spark_int_histogram::IntHistogram,
    sv_breakpoint_evidence::BreakpointEvidence, sv_interval::SVInterval,
    sv_read_metadata::ReadMetadata,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
const BLOCK_SIZE: i32 = 250;
const KS_SIGNIFICANCE: f32 = 3.1E-4;
pub(crate) struct KSWindowFinder<'a> {
    metadata: &'a ReadMetadata,
    histograms: Vec<[IntHistogram; 2]>,
    fillIdx: usize,
    curContig: Option<i32>,
    curEnd: i32,
}
impl<'a> KSWindowFinder<'a> {
    pub(crate) fn new(metadata: &'a ReadMetadata) -> Self {
        let histograms = metadata
            .libraries
            .iter()
            .map(|(_, s)| std::array::from_fn(|_| s.fragmentSizeCDF.createEmptyHistogram()))
            .collect();
        Self {
            metadata,
            histograms,
            fillIdx: 0,
            curContig: None,
            curEnd: 0,
        }
    }
    fn advanceBlock(&mut self, contig: i32, start: i32) {
        let oldIdx = self.fillIdx;
        self.fillIdx ^= 1;
        self.curEnd = self.curEnd.wrapping_add(BLOCK_SIZE);
        if self.curContig != Some(contig) || start >= self.curEnd {
            self.curContig = Some(contig);
            self.curEnd = start.wrapping_add(BLOCK_SIZE);
            for pair in &mut self.histograms {
                pair[oldIdx].clear();
            }
        }
    }
    pub(crate) fn checkHistograms(
        &mut self,
        evidence: &mut Vec<BreakpointEvidence>,
    ) -> HtsResult<()> {
        let Some(contig) = self.curContig else {
            return Ok(());
        };
        let interval = SVInterval::new(
            contig,
            self.curEnd.wrapping_sub(2 * BLOCK_SIZE).max(1),
            self.curEnd,
        )?;
        for (idx, [a, b]) in self.histograms.iter_mut().enumerate() {
            let (old, current) = if self.fillIdx == 0 { (b, a) } else { (a, b) };
            old.addObservations(current);
            let count = old.getTotalObservations();
            if count > 0
                && self.metadata.libraries[idx]
                    .1
                    .fragmentSizeCDF
                    .isDifferentByKSStatistic(old, KS_SIGNIFICANCE)
            {
                evidence.push(BreakpointEvidence::TemplateSizeAnomaly {
                    location: interval,
                    readCount: count as i32,
                });
            }
            old.clear();
        }
        Ok(())
    }
    pub(crate) fn testReadAndGatherEvidence(
        &mut self,
        read: &SAMRecord,
        contig: i32,
        library: usize,
        evidence: &mut Vec<BreakpointEvidence>,
    ) -> HtsResult<()> {
        self.testTemplate(
            read.getAlignmentStart(),
            read.getInferredInsertSize(),
            contig,
            library,
            evidence,
        )
    }
    pub(crate) fn testTemplate(
        &mut self,
        start: i32,
        insertSize: i32,
        contig: i32,
        library: usize,
        evidence: &mut Vec<BreakpointEvidence>,
    ) -> HtsResult<()> {
        if self.curContig != Some(contig) || start >= self.curEnd {
            self.checkHistograms(evidence)?;
            self.advanceBlock(contig, start);
        }
        self.histograms[library][self.fillIdx]
            .addObservation(insertSize.wrapping_abs())
    }
}
