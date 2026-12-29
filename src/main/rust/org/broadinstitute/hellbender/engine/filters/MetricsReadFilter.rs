//! GATK MetricsReadFilter (4.7.0.0).
use std::fmt;

pub(crate) struct MetricsReadFilter {
    pf_read_only: bool,
    aligned_reads_only: bool,
}

impl Default for MetricsReadFilter {
    fn default() -> Self {
        Self::new(true, true)
    }
}

impl MetricsReadFilter {
    pub(crate) fn new(pf_read_only: bool, aligned_reads_only: bool) -> Self {
        Self {
            pf_read_only,
            aligned_reads_only,
        }
    }

    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> bool {
        (!self.pf_read_only || !read.getReadFailsVendorQualityCheckFlag())
            && (!self.aligned_reads_only || crate::read_walker_native::mapped(read))
            && !read.isSecondaryAlignment()
            && !read.getSupplementaryAlignmentFlag()
    }
}

impl fmt::Display for MetricsReadFilter {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            output,
            "[MetricsReadFilter{{pfReadOnly: {}, alignedReadsOnly: {}}}]",
            self.pf_read_only, self.aligned_reads_only
        )
    }
}
