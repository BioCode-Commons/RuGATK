//! GATK counts both ends before dividing paired counts by two. RuPicard
//! supplies the library-size estimate, duplication rate and ROI histogram.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    mark_duplicates_spark_utils::readHasMappedMate,
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    util::FormatValue,
    SAMRecord,
};
use rupicard_core::picard::sam::duplication_metrics::DuplicationMetrics;

#[derive(Default)]
pub(crate) struct GATKDuplicationMetrics(pub(crate) DuplicationMetrics);
impl GATKDuplicationMetrics {
    pub(crate) fn updateMetrics(&mut self, read: &SAMRecord, optical: i32) {
        let m = &mut self.0;
        if !mapped(read) {
            m.unmapped_reads += 1;
        } else if read.getFlags() & (0x100 | 0x800) != 0 {
            m.secondary_or_supplementary_rds += 1;
        } else if !readHasMappedMate(read) {
            m.unpaired_reads_examined += 1;
            m.unpaired_read_duplicates += i64::from(read.getDuplicateReadFlag());
        } else {
            m.read_pairs_examined += 1;
            m.read_pair_duplicates += i64::from(read.getDuplicateReadFlag());
        }
        m.read_pair_optical_duplicates += i64::from(optical);
    }
    pub(crate) fn fields(&mut self, library: &str) -> HtsResult<MetricBase> {
        let m = &mut self.0;
        m.read_pairs_examined /= 2;
        m.read_pair_duplicates /= 2;
        m.calculateDerivedFields()
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(MetricBase::withFields(
            "org.broadinstitute.hellbender.utils.read.markduplicates.GATKDuplicationMetrics",
            [
                MetricField::new("LIBRARY", library),
                MetricField::new("UNPAIRED_READS_EXAMINED", m.unpaired_reads_examined),
                MetricField::new("READ_PAIRS_EXAMINED", m.read_pairs_examined),
                MetricField::new(
                    "SECONDARY_OR_SUPPLEMENTARY_RDS",
                    m.secondary_or_supplementary_rds,
                ),
                MetricField::new("UNMAPPED_READS", m.unmapped_reads),
                MetricField::new("UNPAIRED_READ_DUPLICATES", m.unpaired_read_duplicates),
                MetricField::new("READ_PAIR_DUPLICATES", m.read_pair_duplicates),
                MetricField::new(
                    "READ_PAIR_OPTICAL_DUPLICATES",
                    m.read_pair_optical_duplicates,
                ),
                MetricField::new(
                    "PERCENT_DUPLICATION",
                    m.percent_duplication
                        .map_or(FormatValue::Null, FormatValue::Double),
                ),
                MetricField::new(
                    "ESTIMATED_LIBRARY_SIZE",
                    m.estimated_library_size
                        .map_or(FormatValue::Null, FormatValue::Long),
                ),
            ],
        ))
    }
}
