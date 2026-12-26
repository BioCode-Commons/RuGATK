#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::{floating, formatDouble, integer},
    failure::HtsResult,
    modeled_segment::{ModeledSegment, SimplePosteriorSummary},
};
use std::{io::Write, path::Path};

pub type ModeledSegmentCollection = AbstractSampleLocatableCollection<ModeledSegment>;

impl ModeledSegmentCollection {
    pub const COLUMNS: [&'static str; 11] = [
        "CONTIG",
        "START",
        "END",
        "NUM_POINTS_COPY_RATIO",
        "NUM_POINTS_ALLELE_FRACTION",
        "LOG2_COPY_RATIO_POSTERIOR_10",
        "LOG2_COPY_RATIO_POSTERIOR_50",
        "LOG2_COPY_RATIO_POSTERIOR_90",
        "MINOR_ALLELE_FRACTION_POSTERIOR_10",
        "MINOR_ALLELE_FRACTION_POSTERIOR_50",
        "MINOR_ALLELE_FRACTION_POSTERIOR_90",
    ];

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        let fields: [&str; 8] = std::array::from_fn(|i| Self::COLUMNS[3 + i]);
        Self::read(inputFile, fields, |v, row| {
            ModeledSegment::new(
                v,
                integer(row[0])?,
                integer(row[1])?,
                SimplePosteriorSummary::new(
                    floating(row[2])?,
                    floating(row[3])?,
                    floating(row[4])?,
                ),
                SimplePosteriorSummary::new(
                    floating(row[5])?,
                    floating(row[6])?,
                    floating(row[7])?,
                ),
            )
        })
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, true, &Self::COLUMNS, |r, w| {
            write!(
                w,
                "{}\t{}\t{}\t{}\t{}",
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                r.getNumPointsCopyRatio(),
                r.getNumPointsAlleleFraction()
            )?;
            for s in [
                r.getLog2CopyRatioSimplePosteriorSummary(),
                r.getMinorAlleleFractionSimplePosteriorSummary(),
            ] {
                write!(
                    w,
                    "\t{}\t{}\t{}",
                    formatDouble(s.getDecile10()),
                    formatDouble(s.getDecile50()),
                    formatDouble(s.getDecile90())
                )?;
            }
            writeln!(w)
        })
    }
}
