//! Common SAM-prefixed table reader and ordered, single-sample record storage.
#![allow(non_snake_case)]
use crate::{
    abstract_record_collection::AbstractRecordCollection,
    copy_number_formats_utils::{readTable, validateLocatables},
    copy_number_metadata::Type,
    failure::HtsResult,
    sample_locatable_metadata::SampleLocatableMetadata,
    simple_interval::{Locatable, SimpleInterval},
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
};
use std::{
    fs::File,
    io::BufWriter,
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct AbstractSampleLocatableCollection<T, M: SampleLocatableMetadata = SimpleSampleLocatableMetadata> {
    inner: AbstractRecordCollection<M, T>,
}

impl<T: Locatable, M: SampleLocatableMetadata> AbstractSampleLocatableCollection<T, M> {
    pub fn new(metadata: M, mut records: Vec<T>) -> HtsResult<Self> {
        let dict = metadata.getSequenceDictionary();
        records.sort_by_key(|r| {
            (
                dict.getSequenceIndex(r.getContig().unwrap_or_default()),
                r.getStart(),
                r.getEnd(),
            )
        });
        validateLocatables(&records, dict)?;
        Ok(Self { inner: AbstractRecordCollection::new(metadata, records) })
    }

    pub fn getMetadataType(&self) -> Type {
        Type::SAMPLE_LOCATABLE
    }

    pub fn getMetadata(&self) -> &M {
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
        path: &Path,
        samHeader: bool,
        columns: &[&str],
        encode: impl Fn(&T, &mut BufWriter<File>) -> std::io::Result<()>,
    ) -> HtsResult<()> {
        self.inner.write(path, samHeader, columns, encode)
    }
}

// Reading a SAM header constructs the concrete metadata used by existing tables.
impl<T: Locatable> AbstractSampleLocatableCollection<T> {
    pub(crate) fn read<const N: usize>(
        path: &Path,
        columns: [&str; N],
        decode: impl Fn(SimpleInterval, &[&str]) -> HtsResult<T>,
    ) -> HtsResult<Self> {
        let (header, sample, records) = readTable(path, true, columns, decode)?;
        let metadata = SimpleSampleLocatableMetadata::fromParts(
            sample.expect("validated single-sample table"),
            header.getSequenceDictionary().clone(),
        );
        Ok(Self { inner: AbstractRecordCollection::new(metadata, records) })
    }
}
