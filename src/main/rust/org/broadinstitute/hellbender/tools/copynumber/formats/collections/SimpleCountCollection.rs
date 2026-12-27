//! Local TSV and HDF5 count tables.
#![allow(non_snake_case)]
use crate::{
    copy_number_formats_utils::{readLocatables, validateLocatables},
    copy_number_metadata::Metadata,
    failure::{Failure, HtsResult},
    locatable_metadata::LocatableMetadata,
    simple_count::SimpleCount,
    simple_interval::SimpleInterval,
    simple_locatable_metadata::SimpleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::user,
};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
};

#[derive(Clone, Debug, PartialEq)]
pub struct SimpleCountCollection {
    sample: SimpleSampleMetadata,
    metadata: SimpleLocatableMetadata,
    records: Vec<SimpleCount>,
}

impl SimpleCountCollection {
    pub const COLUMNS: [&'static str; 4] = ["CONTIG", "START", "END", "COUNT"];

    pub fn new(
        sample: SimpleSampleMetadata,
        metadata: SimpleLocatableMetadata,
        mut records: Vec<SimpleCount>,
    ) -> HtsResult<Self> {
        let dict = metadata.getSequenceDictionary();
        records.sort_by_key(|r| {
            (
                dict.getSequenceIndex(r.getContig()),
                r.getStart(),
                r.getEnd(),
            )
        });
        validateLocatables(&records, dict)?;
        Ok(Self {
            sample,
            metadata,
            records,
        })
    }

    pub fn read(file: &Path) -> HtsResult<Self> {
        Self::readAndSubset(file, None)
    }

    pub fn readAndSubset(file: &Path, subset: Option<&HashSet<SimpleInterval>>) -> HtsResult<Self> {
        if file.to_string_lossy().starts_with("gs://") {
            return Err(Failure(
                69,
                "GCS read-count inputs are unavailable in the JVM-free build.".into(),
            ));
        }
        let mut magic = [0; 8];
        let mut input = File::open(file).map_err(user)?;
        let mut collection =
            if input.read_exact(&mut magic).is_ok() && &magic == b"\x89HDF\r\n\x1a\n" {
                crate::hdf5_simple_count_collection::HDF5SimpleCountCollection::read(file)?
            } else {
                Self::readTSV(file)?
            };
        if let Some(subset) = subset {
            collection.retainIntervals(subset);
        }
        Ok(collection)
    }

    pub(crate) fn retainIntervals(&mut self, subset: &HashSet<SimpleInterval>) {
        if !subset.is_empty() {
            self.records.retain(|r| subset.contains(r.getInterval()));
        }
    }

    fn readTSV(file: &Path) -> HtsResult<Self> {
        let (header, sample, records) = readLocatables(file, true, |v, count| {
            SimpleCount::new(Some(v), count.expect("COUNT is a mandatory column"))
        })?;
        Ok(Self {
            sample: sample.expect("validated single-sample table"),
            metadata: SimpleLocatableMetadata::new(header.getSequenceDictionary().clone()),
            records,
        })
    }

    pub fn getMetadata(&self) -> &SimpleLocatableMetadata {
        &self.metadata
    }
    pub fn getSampleMetadata(&self) -> &SimpleSampleMetadata {
        &self.sample
    }
    pub fn getRecords(&self) -> &[SimpleCount] {
        &self.records
    }
    pub fn getIntervals(&self) -> impl Iterator<Item = &SimpleInterval> {
        self.records.iter().map(SimpleCount::getInterval)
    }

    pub fn writeHDF5(&self, outputFile: &Path) -> HtsResult<()> {
        crate::hdf5_simple_count_collection::HDF5SimpleCountCollection::write(outputFile, self)
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        let mut writer = BufWriter::new(File::create(outputFile).map_err(user)?);
        let mut header = self.sample.toHeader();
        header.setSequenceDictionary(self.metadata.getSequenceDictionary().clone());
        writer
            .write_all(header.getSAMString().as_bytes())
            .map_err(user)?;
        writeln!(writer, "{}", Self::COLUMNS.join("\t")).map_err(user)?;
        for v in &self.records {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}",
                v.getContig(),
                v.getStart(),
                v.getEnd(),
                v.getCount()
            )
            .map_err(user)?;
        }
        writer.flush().map_err(user)
    }
}
