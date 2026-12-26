#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::{floating, formatDouble, integer},
    copy_ratio_segment::CopyRatioSegment,
    failure::HtsResult,
};
use std::{io::Write, path::Path};

pub type CopyRatioSegmentCollection = AbstractSampleLocatableCollection<CopyRatioSegment>;

impl CopyRatioSegmentCollection {
    pub const COLUMNS: [&'static str; 5] = [
        "CONTIG",
        "START",
        "END",
        "NUM_POINTS_COPY_RATIO",
        "MEAN_LOG2_COPY_RATIO",
    ];

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        Self::read(inputFile, [Self::COLUMNS[3], Self::COLUMNS[4]], |v, row| {
            CopyRatioSegment::new(v, integer(row[0])?, floating(row[1])?)
        })
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, true, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}",
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                r.getNumPoints(),
                formatDouble(r.getMeanLog2CopyRatio())
            )
        })
    }
}
