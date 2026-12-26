//! Native SAM-prefixed allelic-count records for the allele-fraction model.
#![allow(non_snake_case)]
use crate::{
    allelic_count::AllelicCount,
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_formats_utils::{integer, readRecords, validateLocatables},
    copy_number_metadata::Metadata,
    failure::{Failure, HtsResult},
    locatable_metadata::LocatableMetadata,
    nucleotide::Nucleotide,
    simple_interval::SimpleInterval,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::{Interval, OverlapDetector};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
    sync::Arc,
};

#[derive(Clone, Debug)]
pub struct AllelicCountCollection {
    metadata: SimpleSampleLocatableMetadata,
    records: Vec<AllelicCount>,
}

impl AllelicCountCollection {
    pub const COLUMNS: [&'static str; 6] = [
        "CONTIG",
        "POSITION",
        "REF_COUNT",
        "ALT_COUNT",
        "REF_NUCLEOTIDE",
        "ALT_NUCLEOTIDE",
    ];

    pub fn new(
        metadata: SimpleSampleLocatableMetadata,
        mut records: Vec<AllelicCount>,
    ) -> HtsResult<Self> {
        let dictionary = metadata.getSequenceDictionary();
        records.sort_by_key(|r| {
            (
                dictionary.getSequenceIndex(r.getContig()),
                r.getStart(),
                r.getEnd(),
            )
        });
        validateLocatables(&records, dictionary)?;
        Ok(Self { metadata, records })
    }

    pub fn fromFile(file: &Path) -> HtsResult<Self> {
        let (header, sample, records) = readRecords(file, true, &Self::COLUMNS, |row, indices| {
            let contig = row[indices[0]];
            let position = integer(row[indices[1]])?;
            let refReads = integer(row[indices[2]])?;
            let altReads = integer(row[indices[3]])?;
            let nucleotide = |s: &str| {
                s.encode_utf16().next().map(Nucleotide::decodeChar)
                .ok_or_else(|| Failure(3, "java.lang.StringIndexOutOfBoundsException: String index out of range: 0".into()))
            };
            let reference = nucleotide(row[indices[4]])?;
            let alternate = nucleotide(row[indices[5]])?;
            let point = SimpleInterval::new(Some(contig), position, position)
                .map_err(|e| Failure(3, e.to_string()))?;
            AllelicCount::new(
                Some(Arc::new(point)),
                refReads,
                altReads,
                Some(reference),
                Some(alternate),
            )
            .map_err(illegalArgument)
        })?;
        validateLocatables(&records, header.getSequenceDictionary())?;
        let metadata = SimpleSampleLocatableMetadata::fromParts(
            sample.expect("validated single-sample table"),
            header.getSequenceDictionary().clone(),
        );
        Ok(Self { metadata, records })
    }

    pub fn getMetadata(&self) -> &SimpleSampleLocatableMetadata {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[AllelicCount] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }

    // Use row indices as detector keys. Validated point records are unique
    // and their original order is already the reference dictionary order.
    pub fn getOverlapDetector(&self) -> HtsResult<OverlapDetector<usize>> {
        let mut detector = OverlapDetector::new(0, 0);
        for (i, count) in self.records.iter().enumerate() {
            let interval = Interval::new(count.getContig(), count.getStart(), count.getEnd());
            detector.addLhs(i, &interval).map_err(user)?;
        }
        Ok(detector)
    }

    pub fn write(&self, path: &Path) -> HtsResult<()> {
        let mut writer = BufWriter::new(File::create(path).map_err(user)?);
        writer
            .write_all(self.metadata.toHeader().getSAMString().as_bytes())
            .map_err(user)?;
        writeln!(writer, "{}", Self::COLUMNS.join("\t")).map_err(user)?;
        for count in &self.records {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{:?}\t{:?}",
                count.getContig(),
                count.getEnd(),
                count.getRefReadCount(),
                count.getAltReadCount(),
                count.getRefNucleotide(),
                count.getAltNucleotide()
            )
            .map_err(user)?;
        }
        writer.flush().map_err(user)
    }
}
