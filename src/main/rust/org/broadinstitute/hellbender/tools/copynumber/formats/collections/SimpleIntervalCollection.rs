//! A SAM-prefixed, dictionary-ordered collection of copy-number intervals.
#![allow(non_snake_case)]
use crate::{
    copy_number_formats_utils::{readLocatables, validateLocatables},
    copy_number_metadata::Metadata,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    simple_interval::SimpleInterval,
    simple_locatable_metadata::SimpleLocatableMetadata,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct SimpleIntervalCollection {
    metadata: SimpleLocatableMetadata,
    records: Vec<SimpleInterval>,
}

impl SimpleIntervalCollection {
    pub const COLUMNS: [&'static str; 3] = ["CONTIG", "START", "END"];

    pub fn new(
        metadata: &impl LocatableMetadata,
        mut records: Vec<SimpleInterval>,
    ) -> HtsResult<Self> {
        let dict = metadata.getSequenceDictionary();
        records.sort_by_key(|v| {
            (
                dict.getSequenceIndex(v.getContig()),
                v.getStart(),
                v.getEnd(),
            )
        });
        validateLocatables(&records, dict)?;
        Ok(Self {
            metadata: SimpleLocatableMetadata::fromMetadata(metadata),
            records,
        })
    }

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        let (header, _, records) = readLocatables(inputFile, false, |v, _| Ok(v))?;
        Ok(Self {
            metadata: SimpleLocatableMetadata::new(header.getSequenceDictionary().clone()),
            records,
        })
    }

    pub fn getMetadata(&self) -> &SimpleLocatableMetadata {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[SimpleInterval] {
        &self.records
    }
    pub(crate) fn intoIntervals(self) -> Vec<SimpleInterval> {
        self.records
    }
    pub fn getIntervals(&self) -> &[SimpleInterval] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        let mut writer = BufWriter::new(File::create(outputFile).map_err(user)?);
        writer
            .write_all(self.metadata.toHeader().getSAMString().as_bytes())
            .map_err(user)?;
        writeln!(writer, "{}", Self::COLUMNS.join("\t")).map_err(user)?;
        for v in &self.records {
            writeln!(
                writer,
                "{}\t{}\t{}",
                v.getContig(),
                v.getStart(),
                v.getEnd()
            )
            .map_err(user)?;
        }
        writer.flush().map_err(user)
    }
}
