//! Clustered segments may overlap. Keep input order and the common segment codec.
#![allow(non_snake_case)]
use crate::{
    copy_number_formats_utils::{integer, readRecords},
    copy_number_metadata::{Metadata, Type},
    failure::HtsResult,
    integer_copy_number_segment::IntegerCopyNumberSegment as Segment,
    integer_copy_number_segment_collection::IntegerCopyNumberSegmentCollection as Collection,
    simple_interval::SimpleInterval,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct OverlappingIntegerCopyNumberSegmentCollection {
    metadata: SimpleSampleLocatableMetadata,
    records: Vec<Segment>,
}
impl OverlappingIntegerCopyNumberSegmentCollection {
    pub fn fromFile(path: &Path) -> HtsResult<Self> {
        let (header, sample, records) =
            readRecords(path, true, &Collection::COLUMNS, |row, cols| {
                let interval = SimpleInterval::new(
                    Some(row[cols[0]]),
                    integer(row[cols[1]])?,
                    integer(row[cols[2]])?,
                )
                .map_err(user)?;
                let values: [&str; 7] = std::array::from_fn(|i| row[cols[3 + i]]);
                Collection::decode(interval, &values)
            })?;
        let metadata = SimpleSampleLocatableMetadata::fromParts(
            sample.expect("validated sample"),
            header.getSequenceDictionary().clone(),
        );
        Ok(Self { metadata, records })
    }
    pub fn getMetadataType(&self) -> Type {
        Type::SAMPLE_LOCATABLE
    }
    pub fn getMetadata(&self) -> &SimpleSampleLocatableMetadata {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[Segment] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }
    pub fn write(&self, path: &Path) -> HtsResult<()> {
        let mut w = BufWriter::new(File::create(path).map_err(user)?);
        w.write_all(self.metadata.toHeader().getSAMString().as_bytes())
            .map_err(user)?;
        writeln!(w, "{}", Collection::COLUMNS.join("\t")).map_err(user)?;
        for record in &self.records {
            Collection::encode(record, &mut w).map_err(user)?;
        }
        w.flush().map_err(user)
    }
}
