//! IGV export has a column row but no SAM header.
#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::formatDouble, failure::HtsResult, legacy_segment::LegacySegment,
};
use std::{io::Write, path::Path};

pub type LegacySegmentCollection = AbstractSampleLocatableCollection<LegacySegment>;

impl LegacySegmentCollection {
    pub const COLUMNS: [&'static str; 6] = [
        "Sample",
        "Chromosome",
        "Start",
        "End",
        "Num_Probes",
        "Segment_Mean",
    ];

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, false, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}",
                r.getSampleName(),
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                r.getNumProbes(),
                formatDouble(r.getSegmentMean())
            )
        })
    }
}
