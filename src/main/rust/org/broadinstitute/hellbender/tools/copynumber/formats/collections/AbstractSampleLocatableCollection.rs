//! Common SAM-prefixed table reader and ordered, single-sample record storage.
#![allow(non_snake_case)]
use crate::{
    copy_number_formats_utils::{readTable, validateLocatables},
    copy_number_metadata::Metadata,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    simple_interval::{Locatable, SimpleInterval},
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct AbstractSampleLocatableCollection<T> {
    metadata: SimpleSampleLocatableMetadata,
    records: Vec<T>,
}

impl<T: Locatable> AbstractSampleLocatableCollection<T> {
    pub fn new(metadata: SimpleSampleLocatableMetadata, mut records: Vec<T>) -> HtsResult<Self> {
        let dict = metadata.getSequenceDictionary();
        records.sort_by_key(|r| {
            (
                dict.getSequenceIndex(r.getContig().unwrap_or_default()),
                r.getStart(),
                r.getEnd(),
            )
        });
        validateLocatables(&records, dict)?;
        Ok(Self { metadata, records })
    }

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
        Ok(Self { metadata, records })
    }

    pub fn getMetadata(&self) -> &SimpleSampleLocatableMetadata {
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
        path: &Path,
        samHeader: bool,
        columns: &[&str],
        encode: impl Fn(&T, &mut BufWriter<File>) -> std::io::Result<()>,
    ) -> HtsResult<()> {
        let mut output = BufWriter::new(File::create(path).map_err(user)?);
        if samHeader {
            output
                .write_all(self.metadata.toHeader().getSAMString().as_bytes())
                .map_err(user)?;
        }
        writeln!(output, "{}", columns.join("\t")).map_err(user)?;
        for record in &self.records {
            encode(record, &mut output).map_err(user)?;
        }
        output.flush().map_err(user)
    }
}
