//! The state iterator creates empty regions. Reads are assigned separately.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::{marker::PhantomData, sync::Arc};
pub struct AssemblyRegion<A = SimpleInterval, R = SimpleInterval> {
    header: Arc<SAMFileHeader>,
    activeSpan: SimpleInterval,
    paddedSpan: SimpleInterval,
    isActive: bool,
    contexts: PhantomData<(A, R)>,
}
impl<A, R> AssemblyRegion<A, R> {
    pub fn newWithContexts(
        activeSpan: SimpleInterval,
        isActive: bool,
        padding: i32,
        header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        let length = header
            .getSequence(activeSpan.getContig())
            .ok_or_else(|| {
                Failure(
                    3,
                    format!(
                        "java.lang.IllegalArgumentException: unknown contig id {}",
                        activeSpan.getContig()
                    ),
                )
            })?
            .getSequenceLength();
        let paddedSpan = activeSpan
            .expandWithinContig(padding, length)
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IllegalArgumentException: paddedSpan cannot be null".into(),
                )
            })?;
        Ok(Self {
            header,
            activeSpan,
            paddedSpan,
            isActive,
            contexts: PhantomData,
        })
    }
    pub fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn isActive(&self) -> bool {
        self.isActive
    }
    pub fn getSpan(&self) -> &SimpleInterval {
        &self.activeSpan
    }
    pub fn getPaddedSpan(&self) -> &SimpleInterval {
        &self.paddedSpan
    }
}

/// Locus data retained only when the caller requested pileups.
pub struct RegionAlignmentContext {
    pub interval: SimpleInterval,
    pub(crate) elements: Vec<crate::locus_walker_context::PileupElement>,
}
impl RegionAlignmentContext {
    pub fn getBasePileup(
        &self,
    ) -> impl ExactSizeIterator<Item = crate::assembly_region_evaluator::PileupElement<'_>> {
        self.elements
            .iter()
            .map(crate::assembly_region_evaluator::PileupElement)
    }
}
pub type RegionAlignmentData =
    crate::alignment_and_reference_context::AlignmentData<RegionAlignmentContext, SimpleInterval>;

/// Read-backed view for a region formed after sharding. The records remain
/// owned by the partition and are never converted to a second SAMRecord.
pub struct AssemblyRegionWithReads<'a> {
    region: AssemblyRegion,
    alignmentData: Vec<RegionAlignmentData>,
    reads: Vec<&'a ruhtsjdk::htsjdk::samtools::SAMRecord>,
}
impl std::ops::Deref for AssemblyRegionWithReads<'_> {
    type Target = AssemblyRegion;
    fn deref(&self) -> &Self::Target {
        &self.region
    }
}
impl<'a> AssemblyRegionWithReads<'a> {
    pub(crate) fn new(region: AssemblyRegion) -> Self {
        Self {
            region,
            reads: Vec::new(),
            alignmentData: Vec::new(),
        }
    }
    pub(crate) fn addAll(
        &mut self,
        reads: impl IntoIterator<Item = HtsResult<&'a ruhtsjdk::htsjdk::samtools::SAMRecord>>,
    ) -> HtsResult<()> {
        for read in reads {
            self.add(read?)?;
        }
        Ok(())
    }
    pub(crate) fn add(&mut self, read: &'a ruhtsjdk::htsjdk::samtools::SAMRecord) -> HtsResult<()> {
        use crate::{
            activity_profile_state::invalid, positional_downsampler_native::commonToString,
        };
        let start = read.getAlignmentStart();
        let contig = read.getReferenceName();
        let end = read
            .getAlignmentEnd()
            .map_err(|e| Failure(3, e.to_string()))?;
        let padded = self.getPaddedSpan();
        if contig != padded.getContig() || start > padded.getEnd() || end < padded.getStart() {
            return Err(invalid(format!("Read location {contig}:{start}-{end} doesn't overlap with active region padded span {padded}")));
        }
        if let Some(last) = self.reads.last() {
            if last.getReferenceName() != contig {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion not on the same contig as other reads: lastRead {} attempting to add {}",commonToString(last)?,commonToString(read)?)));
            }
            if start < last.getAlignmentStart() {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion out of order w.r.t. other reads: lastRead {} at {} attempting to add {} at {start}",commonToString(last)?,last.getAlignmentStart(),commonToString(read)?)));
            }
        }
        self.reads.push(read);
        Ok(())
    }
    pub fn getReads(&self) -> &[&'a ruhtsjdk::htsjdk::samtools::SAMRecord] {
        &self.reads
    }
    pub fn size(&self) -> usize {
        self.reads.len()
    }
    pub fn getAlignmentData(&self) -> &[RegionAlignmentData] {
        &self.alignmentData
    }
    pub fn addAllAlignmentData(&mut self, data: impl IntoIterator<Item = RegionAlignmentData>) {
        self.alignmentData.extend(data);
    }
    pub fn clearReads(&mut self) {
        self.reads.clear()
    }
}
