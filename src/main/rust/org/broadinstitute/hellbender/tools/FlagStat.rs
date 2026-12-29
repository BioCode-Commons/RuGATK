//! GATK 4.7.0.0 FlagStat, after ReadWalker has applied the read filters.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    optional_text_output_argument_collection::OptionalTextOutputArgumentCollection,
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[derive(Default)]
pub(crate) struct FlagStatus {
    readCount: i64,
    QC_failure: i64,
    duplicates: i64,
    mapped: i64,
    paired_in_sequencing: i64,
    read1: i64,
    read2: i64,
    properly_paired: i64,
    with_itself_and_mate_mapped: i64,
    singletons: i64,
    with_mate_mapped_to_a_different_chr: i64,
    with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5: i64,
}

impl FlagStatus {
    fn add(&mut self, read: &SAMRecord) {
        let flags = read.getFlags();
        let aligned = mapped(read);
        self.readCount = self.readCount.wrapping_add(1);
        self.QC_failure = self
            .QC_failure
            .wrapping_add(i64::from(read.getReadFailsVendorQualityCheckFlag()));
        self.duplicates = self
            .duplicates
            .wrapping_add(i64::from(read.getDuplicateReadFlag()));
        self.mapped = self.mapped.wrapping_add(i64::from(aligned));
        if !read.getReadPairedFlag() {
            return;
        }
        self.paired_in_sequencing = self.paired_in_sequencing.wrapping_add(1);
        if flags & 0x80 != 0 {
            self.read2 = self.read2.wrapping_add(1);
        } else if flags & 0x40 != 0 {
            self.read1 = self.read1.wrapping_add(1);
        }
        self.properly_paired = self
            .properly_paired
            .wrapping_add(i64::from(flags & 0x2 != 0));
        if !aligned {
            return;
        }
        // SAMRecordToGATKReadAdapter.mateIsUnmapped also checks the mate's
        // contig and position when the SAM mate-unmapped bit is clear.
        if flags & 0x8 != 0
            || read.getMateReferenceName() == "*"
            || read.getMateAlignmentStart() == 0
        {
            self.singletons = self.singletons.wrapping_add(1);
            return;
        }
        self.with_itself_and_mate_mapped = self.with_itself_and_mate_mapped.wrapping_add(1);
        if read.getReferenceName() != read.getMateReferenceName() {
            self.with_mate_mapped_to_a_different_chr =
                self.with_mate_mapped_to_a_different_chr.wrapping_add(1);
            if read.getMappingQuality() >= 5 {
                self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5 = self
                    .with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5
                    .wrapping_add(1);
            }
        }
    }

    pub(crate) fn toString(&self) -> String {
        // DecimalFormat("#0.00") uses half-even rounding. The original
        // evaluates the division as float, then multiplies as double.
        // Empty traversals produce 0/0, printed as NaN.
        let percent = |n: i64| f64::from(n as f32 / self.readCount as f32) * 100.0;
        format!(
            concat!(
                "{} in total\n",
                "{} QC failure\n",
                "{} duplicates\n",
                "{} mapped ({:.2}%)\n",
                "{} paired in sequencing\n",
                "{} read1\n",
                "{} read2\n",
                "{} properly paired ({:.2}%)\n",
                "{} with itself and mate mapped\n",
                "{} singletons ({:.2}%)\n",
                "{} with mate mapped to a different chr\n",
                "{} with mate mapped to a different chr (mapQ>=5)"
            ),
            self.readCount,
            self.QC_failure,
            self.duplicates,
            self.mapped,
            percent(self.mapped),
            self.paired_in_sequencing,
            self.read1,
            self.read2,
            self.properly_paired,
            percent(self.properly_paired),
            self.with_itself_and_mate_mapped,
            self.singletons,
            percent(self.singletons),
            self.with_mate_mapped_to_a_different_chr,
            self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5,
        )
    }
}

pub(crate) fn apply(sum: &mut FlagStatus, read: &SAMRecord) -> HtsResult<()> {
    sum.add(read);
    Ok(())
}

pub(crate) fn onTraversalSuccess(
    sum: FlagStatus,
    output: &OptionalTextOutputArgumentCollection<'_>,
    _info: bool,
) -> HtsResult<String> {
    let summary = sum.toString();
    output.print(&summary)?;
    Ok(summary)
}
