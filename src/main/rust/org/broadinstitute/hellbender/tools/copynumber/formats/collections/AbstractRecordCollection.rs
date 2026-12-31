//! Metadata, immutable record views and SAM-prefixed table I/O. The concrete
//! collections supply their column names and codecs at the read or write call.
#![allow(non_snake_case)]
use crate::{
    copy_number_metadata::Metadata,
    failure::HtsResult,
    simple_sample_metadata::SimpleSampleMetadata,
    table_reader_native::TableReader,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{
    util::{BufferedLineReader, IOUtil},
    SAMFileHeader, SAMTextHeaderCodec,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub use crate::copy_number_formats_utils::formatDouble;

#[derive(Clone, Debug, PartialEq)]
pub struct AbstractRecordCollection<M: Metadata, T> {
    metadata: M,
    records: Vec<T>,
}

impl<M: Metadata, T> AbstractRecordCollection<M, T> {
    pub fn new(metadata: M, records: Vec<T>) -> Self {
        Self { metadata, records }
    }

    pub fn getMetadata(&self) -> &M {
        &self.metadata
    }

    pub fn getRecords(&self) -> &[T] {
        &self.records
    }

    pub fn size(&self) -> usize {
        self.records.len()
    }

    pub(crate) fn intoRecords(self) -> Vec<T> {
        self.records
    }

    pub fn write(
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

pub(crate) fn readRecords<T>(
    path: &Path,
    sampleRequired: bool,
    required: &[&str],
    decode: impl Fn(&[&str], &[usize]) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    readNumberedRecords(path, sampleRequired, required, |row, indices, _| {
        decode(row, indices)
    })
}

pub(crate) fn readNumberedRecords<T>(
    path: &Path,
    sampleRequired: bool,
    required: &[&str],
    decode: impl Fn(&[&str], &[usize], i32) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    // RecordCollectionReader first parses the table, including SAM
    // comments. A quoted field can continue across physical header lines.
    // Decode the SAM metadata separately, as RecordCollectionReader.getHeader does.
    let mut table = TableReader::withCommentPrefix(path, '@')?;
    let mut reader = BufferedLineReader::new(IOUtil::openFileForReading(path).map_err(user)?);
    let header = SAMTextHeaderCodec::new()
        .decode(&mut reader, path.to_str())
        .map_err(user)?;
    let sample = sampleRequired
        .then(|| SimpleSampleMetadata::fromHeader(&header))
        .transpose()?;
    let indices = table.mandatoryColumnIndices(required)?;
    let mut records = Vec::new();
    while let Some(record) = table.readRecord(|line| {
        line.withValues(|row| decode(row, &indices, line.getLineNumber() as i32))
    })? {
        records.push(record);
    }
    Ok((header, sample, records))
}
