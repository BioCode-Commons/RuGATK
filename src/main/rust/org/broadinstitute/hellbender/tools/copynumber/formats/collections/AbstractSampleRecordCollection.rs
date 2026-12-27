//! Sample-only metadata and encounter-order records for posterior tables.
#![allow(non_snake_case)]
use crate::{
    copy_number_formats_utils::readRecords,
    copy_number_metadata::{Metadata, Type},
    failure::HtsResult,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct AbstractSampleRecordCollection<T> {
    metadata: SimpleSampleMetadata,
    records: Vec<T>,
}

impl<T> AbstractSampleRecordCollection<T> {
    pub(crate) fn intoRecords(self) -> Vec<T> {
        self.records
    }

    pub fn new(metadata: SimpleSampleMetadata, records: Vec<T>) -> Self {
        Self { metadata, records }
    }

    pub(crate) fn read(
        inputFile: &Path,
        columns: &[&str],
        decode: impl Fn(&[&str], &[usize]) -> HtsResult<T>,
    ) -> HtsResult<Self> {
        let (_, sample, records) = readRecords(inputFile, true, columns, decode)?;
        Ok(Self::new(
            sample.expect("validated single-sample table"),
            records,
        ))
    }

    pub fn getMetadataType(&self) -> Type {
        Type::SAMPLE
    }
    pub fn getMetadata(&self) -> &SimpleSampleMetadata {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[T] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }

    pub(crate) fn writeRecords(
        &self,
        file: &Path,
        columns: &[&str],
        encode: impl Fn(&T, &mut BufWriter<File>) -> std::io::Result<()>,
    ) -> HtsResult<()> {
        let mut output = BufWriter::new(File::create(file).map_err(user)?);
        output
            .write_all(self.metadata.toHeader().getSAMString().as_bytes())
            .map_err(user)?;
        writeln!(output, "{}", columns.join("\t")).map_err(user)?;
        for record in &self.records {
            encode(record, &mut output).map_err(user)?;
        }
        output.flush().map_err(user)
    }
}
