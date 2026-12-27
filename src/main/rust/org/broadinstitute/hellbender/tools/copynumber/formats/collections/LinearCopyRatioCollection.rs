#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::{dataLineDouble, floating},
    failure::HtsResult,
    linear_copy_ratio::LinearCopyRatio,
};
use std::{io::Write, path::Path};

pub type LinearCopyRatioCollection = AbstractSampleLocatableCollection<LinearCopyRatio>;
impl LinearCopyRatioCollection {
    pub const COLUMNS: [&'static str; 4] = ["CONTIG", "START", "END", "LINEAR_COPY_RATIO"];
    pub fn fromFile(path: &Path) -> HtsResult<Self> {
        Self::read(path, [Self::COLUMNS[3]], |interval, row| {
            Ok(LinearCopyRatio::new(interval, floating(row[0])?))
        })
    }
    pub fn write(&self, output: &Path) -> HtsResult<()> {
        self.writeRecords(output, true, &Self::COLUMNS, |r, w| {
            writeln!(
                w,
                "{}\t{}\t{}\t{}",
                r.getContig(),
                r.getStart(),
                r.getEnd(),
                dataLineDouble(r.getLinearCopyRatio())
            )
        })
    }
}
