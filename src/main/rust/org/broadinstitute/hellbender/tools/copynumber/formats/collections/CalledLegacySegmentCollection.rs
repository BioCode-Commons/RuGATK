//! Called IGV export. The SAM header is suppressed as in the upstream writer.
#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    called_legacy_segment::CalledLegacySegment, copy_number_formats_utils::formatDouble,
    failure::HtsResult,
};
use std::{io::Write, path::Path};

pub type CalledLegacySegmentCollection = AbstractSampleLocatableCollection<CalledLegacySegment>;

impl CalledLegacySegmentCollection {
    pub const COLUMNS: [&'static str; 7] = [
        "Sample",
        "Chromosome",
        "Start",
        "End",
        "Num_Probes",
        "Call",
        "Segment_Mean",
    ];

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, false, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.getSampleName(),
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                r.getNumProbes(),
                r.getCall().getOutputString(),
                formatDouble(r.getSegmentMean())
            )
        })
    }
}
