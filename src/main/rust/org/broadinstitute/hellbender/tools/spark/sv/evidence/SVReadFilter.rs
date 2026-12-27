//! Eligibility for primary mapped reads and template-length observations.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
    structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) struct SVReadFilter(pub(crate) FindBreakpointEvidenceSparkArgumentCollection);
impl SVReadFilter {
    pub(crate) fn notJunk(read: &SAMRecord) -> bool {
        !read.getDuplicateReadFlag() && !read.getReadFailsVendorQualityCheckFlag()
    }
    pub(crate) fn isPrimaryLine(read: &SAMRecord) -> bool {
        read.getFlags() & (0x100 | 0x800) == 0
    }
    pub(crate) fn isMapped(read: &SAMRecord) -> bool {
        Self::notJunk(read) && mapped(read)
    }
    pub(crate) fn isMappedPrimary(read: &SAMRecord) -> bool {
        Self::isMapped(read) && Self::isPrimaryLine(read)
    }
    pub(crate) fn isMappedToPrimaryContig(
        read: &SAMRecord,
        contig: i32,
        ignore: &std::collections::HashSet<i32>,
    ) -> bool {
        Self::notJunk(read) && mapped(read) && !ignore.contains(&contig)
    }
    pub(crate) fn isEvidence(&self, read: &SAMRecord, aligned: i32) -> bool {
        Self::notJunk(read)
            && mapped(read)
            && read.getMappingQuality() >= self.0.minEvidenceMapQ
            && aligned >= self.0.minEvidenceMatchLength
            && read.getFlags() & 0x100 == 0
    }
    pub(crate) fn containedInRegionToIgnore(
        interval: crate::sv_interval::SVInterval,
        regions: &crate::sv_interval_tree::SVIntervalTree,
    ) -> bool {
        regions
            .overlappers(interval)
            .any(|r| r.overlapLen(interval) == interval.getLength())
    }
    pub(crate) fn isTemplateLenTestable(&self, read: &SAMRecord, aligned: i32) -> HtsResult<bool> {
        // The caller has already applied isMappedPrimary.
        if read.getMappingQuality() < self.0.minEvidenceMapQ
            || aligned < self.0.minEvidenceMatchLength
        {
            return Ok(false);
        }
        if !read.getReadPairedFlag() {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Cannot get mate information for an unpaired read".into()));
        }
        Ok(read.getFlags() & 8 == 0
            && read.getMateReferenceName() != "*"
            && read.getMateAlignmentStart() != 0
            && !read.getReadNegativeStrandFlag()
            && read.getFlags() & 32 != 0
            && read.getReferenceName() == read.getMateReferenceName()
            && read
                .getAlignmentStart()
                .wrapping_sub(self.0.allowedShortFragmentOverhang)
                <= read.getMateAlignmentStart())
    }
}
