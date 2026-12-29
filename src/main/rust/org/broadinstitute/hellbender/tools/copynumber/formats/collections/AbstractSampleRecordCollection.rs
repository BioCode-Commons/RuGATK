//! Sample-only metadata and encounter-order records for posterior tables.
#![allow(non_snake_case)]
use crate::{
    abstract_record_collection::{readRecords, AbstractRecordCollection},
    copy_number_metadata::Type,
    failure::HtsResult,
    simple_sample_metadata::SimpleSampleMetadata,
};
use std::{
    fs::File,
    io::BufWriter,
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct AbstractSampleRecordCollection<T> {
    inner: AbstractRecordCollection<SimpleSampleMetadata, T>,
}

impl<T> AbstractSampleRecordCollection<T> {
    pub(crate) fn intoRecords(self) -> Vec<T> {
        self.inner.intoRecords()
    }

    pub fn new(metadata: SimpleSampleMetadata, records: Vec<T>) -> Self {
        Self { inner: AbstractRecordCollection::new(metadata, records) }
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
        self.inner.getMetadata()
    }
    pub fn getRecords(&self) -> &[T] {
        self.inner.getRecords()
    }
    pub fn size(&self) -> usize {
        self.inner.size()
    }

    pub(crate) fn writeRecords(
        &self,
        file: &Path,
        columns: &[&str],
        encode: impl Fn(&T, &mut BufWriter<File>) -> std::io::Result<()>,
    ) -> HtsResult<()> {
        self.inner.write(file, true, columns, encode)
    }
}
