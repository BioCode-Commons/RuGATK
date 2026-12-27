#![allow(non_snake_case)]
use crate::{
    abstract_sample_record_collection::AbstractSampleRecordCollection,
    copy_number_formats_utils::{dataLineDouble, floating},
    failure::HtsResult,
    germline_cnv_naming_constants::DEFAULT_GCNV_OUTPUT_COLUMN_PREFIX,
};
use std::{io::Write, path::Path};

pub type NonLocatableDoubleCollection = AbstractSampleRecordCollection<f64>;
impl NonLocatableDoubleCollection {
    fn defaultColumnName() -> String {
        format!("{DEFAULT_GCNV_OUTPUT_COLUMN_PREFIX}0")
    }
    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        Self::read(inputFile, &[&Self::defaultColumnName()], |row, i| {
            floating(row[i[0]])
        })
    }
    pub fn write(&self, output: &Path) -> HtsResult<()> {
        self.writeRecords(output, &[&Self::defaultColumnName()], |v, w| {
            writeln!(w, "{}", dataLineDouble(*v))
        })
    }
}
