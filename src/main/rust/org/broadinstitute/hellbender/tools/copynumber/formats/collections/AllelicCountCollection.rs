//! In-memory allele counts with the sample metadata of their collector.
#![allow(non_snake_case)]
use crate::{
    abstract_locatable_collection::sortRecords, allelic_count::AllelicCount,
    reference_types::HtsResult, sample_locatable_metadata::SampleLocatableMetadata,
};
use jni::JNIEnv;
use std::sync::Arc;

pub struct AllelicCountCollection<M> {
    metadata: Arc<M>,
    records: Vec<AllelicCount>,
}
impl<M: SampleLocatableMetadata> AllelicCountCollection<M> {
    pub fn new(env: &mut JNIEnv, metadata: Arc<M>, records: &[AllelicCount]) -> HtsResult<Self> {
        let records = sortRecords(env, records, metadata.getSequenceDictionary())?;
        Ok(Self { metadata, records })
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }
    pub fn getMetadata(&self) -> &M {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[AllelicCount] {
        &self.records
    }
    pub(crate) fn intoRecords(self) -> Vec<AllelicCount> {
        self.records
    }
}

use crate::{
    abstract_locatable_collection::prepareRecords, abstract_record_collection,
    copy_number_argument_validation_utils::illegalArgument, data_line::DataLine,
    nucleotide::Nucleotide, reference_types::Failure, simple_interval::SimpleInterval,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata, table_reader::DataRow,
};
use jni::objects::JObject;

const COLUMNS: &[&str] = &[
    "CONTIG",
    "POSITION",
    "REF_COUNT",
    "ALT_COUNT",
    "REF_NUCLEOTIDE",
    "ALT_NUCLEOTIDE",
];

fn decode(env: &mut JNIEnv, row: DataRow) -> HtsResult<AllelicCount> {
    let contig = row.get_enum("CONTIG")?;
    let position = row.getInt_enum(env, "POSITION")?;
    let refReadCount = row.getInt_enum(env, "REF_COUNT")?;
    let altReadCount = row.getInt_enum(env, "ALT_COUNT")?;
    let base = |column: &str| -> HtsResult<Nucleotide> {
        let value = row.get(column)?;
        let first = value.encode_utf16().next().ok_or_else(|| {
            Failure(
                3,
                "java.lang.StringIndexOutOfBoundsException: String index out of range: 0".into(),
            )
        })?;
        Ok(Nucleotide::decodeChar(first))
    };
    let refNucleotide = base("REF_NUCLEOTIDE")?;
    let altNucleotide = base("ALT_NUCLEOTIDE")?;
    let interval = SimpleInterval::new(Some(contig), position, position)
        .map_err(|e| Failure(3, e.to_string()))?;
    AllelicCount::new(
        Some(Arc::new(interval)),
        refReadCount,
        altReadCount,
        Some(refNucleotide),
        Some(altNucleotide),
    )
    .map_err(illegalArgument)
}

fn encode(record: &AllelicCount, line: &mut DataLine) -> HtsResult<()> {
    line.set("CONTIG", record.getContig().to_owned())?;
    line.set_long("POSITION", record.getEnd().into())?;
    line.set_long("REF_COUNT", record.getRefReadCount().into())?;
    line.set_long("ALT_COUNT", record.getAltReadCount().into())?;
    line.set(
        "REF_NUCLEOTIDE",
        record.getRefNucleotide().encodeAsString().to_owned(),
    )?;
    line.set(
        "ALT_NUCLEOTIDE",
        record.getAltNucleotide().encodeAsString().to_owned(),
    )
}

impl AllelicCountCollection<SimpleSampleLocatableMetadata> {
    pub fn fromFile(env: &mut JNIEnv, file: &JObject) -> HtsResult<Self> {
        use crate::java_stack_trace::Site;
        let callers = |line| {
            [
            Site::new("org.broadinstitute.hellbender.tools.copynumber.formats.collections.AbstractLocatableCollection","<init>","AbstractLocatableCollection.java",line),
            Site::new("org.broadinstitute.hellbender.tools.copynumber.formats.collections.AbstractSampleLocatableCollection","<init>","AbstractSampleLocatableCollection.java",44),
            Site::new("org.broadinstitute.hellbender.tools.copynumber.formats.collections.AllelicCountCollection","<init>","AllelicCountCollection.java",58),
        ]
        };
        let (metadata, mut records) = abstract_record_collection::read(env, file, COLUMNS, decode)
            .map_err(|e| abstract_record_collection::propagate(e, &callers(58)))?;
        prepareRecords(env, &mut records, metadata.getSequenceDictionary(), false)
            .map_err(|e| abstract_record_collection::propagate(e, &callers(59)))?;
        Ok(Self {
            metadata: Arc::new(metadata),
            records,
        })
    }
    pub fn write(&self, env: &mut JNIEnv, file: &JObject) -> HtsResult<()> {
        abstract_record_collection::write(env, file, &self.metadata, &self.records, COLUMNS, encode)
    }
}
