#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    called_copy_ratio_segment::{Call, CalledCopyRatioSegment},
    copy_number_formats_utils::{floating, formatDouble, integer},
    copy_ratio_segment::CopyRatioSegment,
    failure::HtsResult,
    variant_walker::native::user,
};
use std::{io::Write, path::Path};

pub type CalledCopyRatioSegmentCollection =
    AbstractSampleLocatableCollection<CalledCopyRatioSegment>;

impl CalledCopyRatioSegmentCollection {
    pub const COLUMNS: [&'static str; 6] = [
        "CONTIG",
        "START",
        "END",
        "NUM_POINTS_COPY_RATIO",
        "MEAN_LOG2_COPY_RATIO",
        "CALL",
    ];

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        Self::read(
            inputFile,
            [Self::COLUMNS[3], Self::COLUMNS[4], Self::COLUMNS[5]],
            |v, row| {
                let count = integer(row[0])?;
                let mean = floating(row[1])?;
                let call = Call::fromOutputString(row[2])
                    .ok_or_else(|| user(format!("Bad input: Invalid call: {}", row[2])))?;
                Ok(CalledCopyRatioSegment::new(
                    CopyRatioSegment::new(v, count, mean)?,
                    call,
                ))
            },
        )
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, true, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}",
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                r.getNumPoints(),
                formatDouble(r.getMeanLog2CopyRatio()),
                r.getCall().getOutputString()
            )
        })
    }
}
