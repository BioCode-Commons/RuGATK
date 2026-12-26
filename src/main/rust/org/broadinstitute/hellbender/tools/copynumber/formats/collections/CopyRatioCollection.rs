#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::{floating, formatDouble},
    copy_ratio::CopyRatio,
    failure::HtsResult,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::OverlapDetector;
use std::{io::Write, path::Path};

pub type CopyRatioCollection = AbstractSampleLocatableCollection<CopyRatio>;

impl CopyRatioCollection {
    pub const COLUMNS: [&'static str; 4] = ["CONTIG", "START", "END", "LOG2_COPY_RATIO"];

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        Self::read(inputFile, [Self::COLUMNS[3]], |v, row| {
            CopyRatio::new(v, floating(row[0])?)
        })
    }

    pub fn getLog2CopyRatioValues(&self) -> Vec<f64> {
        self.getRecords()
            .iter()
            .map(CopyRatio::getLog2CopyRatioValue)
            .collect()
    }

    pub fn getMidpointOverlapDetector(&self) -> HtsResult<OverlapDetector<CopyRatio>> {
        let midpoints = self
            .getRecords()
            .iter()
            .map(|cr| CopyRatio::new(cr.getMidpoint()?, cr.getLog2CopyRatioValue()))
            .collect::<HtsResult<Vec<_>>>()?;
        OverlapDetector::create(&midpoints).map_err(user)
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, true, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}",
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                formatDouble(r.getLog2CopyRatioValue())
            )
        })
    }
}
