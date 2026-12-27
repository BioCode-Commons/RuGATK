#![allow(non_snake_case)]
use crate::{
    abstract_sample_record_collection::AbstractSampleRecordCollection,
    copy_number_formats_utils::{integer, readNumberedRecords},
    failure::HtsResult,
    germline_cnv_naming_constants::BASELINE_COPY_NUMBER_TABLE_COLUMN,
    integer_copy_number_state::IntegerCopyNumberState,
    variant_walker::native::user,
};
use std::{io::Write, path::Path};

pub type BaselineCopyNumberCollection = AbstractSampleRecordCollection<IntegerCopyNumberState>;
impl BaselineCopyNumberCollection {
    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        let (_, sample, records) = readNumberedRecords(
            inputFile,
            true,
            &[BASELINE_COPY_NUMBER_TABLE_COLUMN],
            |row, i, n| {
                let count = integer(row[i[0]])?;
                IntegerCopyNumberState::new(count).map_err(|_| {
                    user(format!(
                        "Bad input: Error parsing baseline copy-number file ({}) at line {n}.",
                        std::path::absolute(inputFile)
                            .unwrap_or_else(|_| inputFile.to_owned())
                            .display()
                    ))
                })
            },
        )?;
        Ok(Self::new(sample.expect("validated sample"), records))
    }
    pub fn write(&self, output: &Path) -> HtsResult<()> {
        self.writeRecords(output, &[BASELINE_COPY_NUMBER_TABLE_COLUMN], |v, w| {
            writeln!(w, "{}", v.getCopyNumber())
        })
    }
}
