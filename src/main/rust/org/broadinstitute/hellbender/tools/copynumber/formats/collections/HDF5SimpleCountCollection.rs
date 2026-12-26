//! HDF5SimpleCountCollection.java — single-sample count matrices.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_metadata::Metadata,
    copy_number_sample_metadata::SampleMetadata,
    failure::HtsResult,
    hdf5_file::{HDF5File, Writer},
    hdf5_utils,
    simple_count::SimpleCount,
    simple_count_collection::SimpleCountCollection,
    simple_locatable_metadata::SimpleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{util::BufferedLineReader, SAMTextHeaderCodec};
use std::path::Path;

const SAMPLE_NAME_PATH: &str = "/sample_metadata/sample_name";
const SEQUENCE_DICTIONARY_PATH: &str = "/locatable_metadata/sequence_dictionary";
const INTERVALS_GROUP_NAME: &str = "/intervals";
const COUNTS_PATH: &str = "/counts/values";

pub(crate) struct HDF5SimpleCountCollection;
impl HDF5SimpleCountCollection {
    pub(crate) fn read(input: &Path) -> HtsResult<SimpleCountCollection> {
        let file = HDF5File::open(input).map_err(user)?;
        let strings = file.readStringArray(SAMPLE_NAME_PATH).map_err(user)?;
        let sample = SimpleSampleMetadata::new(
            strings
                .first()
                .ok_or_else(|| user("Missing HDF5 sample name"))?,
        )?;
        let headers = file
            .readStringArray(SEQUENCE_DICTIONARY_PATH)
            .map_err(user)?;
        let mut reader = BufferedLineReader::fromString(
            headers
                .first()
                .ok_or_else(|| user("Missing HDF5 sequence dictionary"))?,
        );
        let header = SAMTextHeaderCodec::new()
            .decode(&mut reader, input.to_str())
            .map_err(user)?;
        let metadata = SimpleLocatableMetadata::new(header.getSequenceDictionary().clone());
        let intervals = hdf5_utils::readIntervals(&file, INTERVALS_GROUP_NAME)?;
        let counts = file.readDoubleMatrix(COUNTS_PATH, 1).map_err(user)?;
        if intervals.len() != counts.cols {
            return Err(illegalArgument(
                "Number of intervals and counts must match.",
            ));
        }
        let records = intervals
            .into_iter()
            .enumerate()
            .map(|(i, interval)| {
                SimpleCount::new(Some(interval), counts.get(0, i).map_err(user)? as i32)
            })
            .collect::<HtsResult<_>>()?;
        SimpleCountCollection::new(sample, metadata, records)
    }
    pub(crate) fn write(out: &Path, collection: &SimpleCountCollection) -> HtsResult<()> {
        // Construction of SimpleCountCollection enforces unique ordered
        // intervals. Each SimpleCount owns one non-negative integer count.
        let records = collection.getRecords();
        if records.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let mut file = Writer::new();
        file.makeStringArray(
            SAMPLE_NAME_PATH,
            &[collection.getSampleMetadata().getSampleName()],
        )
        .map_err(user)?;
        let header = collection.getMetadata().toHeader().getSAMString();
        file.makeStringArray(SEQUENCE_DICTIONARY_PATH, &[&header])
            .map_err(user)?;
        hdf5_utils::writeIntervals(&mut file, INTERVALS_GROUP_NAME, records)?;
        file.makeDoubleMatrix(
            COUNTS_PATH,
            1,
            records.len(),
            records.iter().map(|r| f64::from(r.getCount())),
        )
        .map_err(user)?;
        file.close(out).map_err(user)
    }
}
