//! Indexed access to the essential members of a GATK STR archive.
#![allow(non_snake_case)]
use crate::{
    dragstr_locus_utils::{BinaryTableIndex, SitesReader},
    failure::HtsResult,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    str_decimation_table::STRDecimationTable,
    str_table_file_builder::StagingDirectory,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::BufferedLineReader, SAMSequenceDictionary, SAMSequenceDictionaryCodec},
};
use std::{fs::File, path::Path};
pub(crate) const SITES_FILE_NAME: &str = "sites.bin";
pub(crate) const SITES_INDEX_FILE_NAME: &str = "sites.idx";
pub(crate) const REF_DICTIONARY_FILE_NAME: &str = "reference.dict";
pub(crate) const DECIMATION_TABLE_FILE_NAME: &str = "decimation.txt";
const ESSENTIAL_FILES: [&str; 4] = [
    SITES_FILE_NAME,
    SITES_INDEX_FILE_NAME,
    REF_DICTIONARY_FILE_NAME,
    DECIMATION_TABLE_FILE_NAME,
];
pub(crate) struct STRTableFile {
    dir: StagingDirectory,
    index: BinaryTableIndex,
    dictionary: SAMSequenceDictionary,
    pub(crate) decimationTable: STRDecimationTable,
}
impl STRTableFile {
    pub(crate) fn open(raw: &str, tmp: Option<&Path>) -> HtsResult<Self> {
        let dir = StagingDirectory::new(tmp).map_err(user)?;
        let failure = |text: String| {
            exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                text,
            )
        };
        let path = HtsPath::new(raw).map_err(user)?;
        crate::zip_utils::unzip(&path.toPath().map_err(user)?, &dir.0, &ESSENTIAL_FILES)
            .map_err(|_| failure(format!("issues loading str-table-file at {raw}")))?;
        for file in ESSENTIAL_FILES {
            if !dir.0.join(file).is_file() {
                return Err(failure(format!(
                    "missing files in the str-table zip: e.g. {file}"
                )));
            }
        }
        let source = dir.0.join(REF_DICTIONARY_FILE_NAME);
        let mut reader = BufferedLineReader::new(File::open(&source).map_err(user)?);
        let dictionary = SAMSequenceDictionaryCodec::forDecoding()
            .decode(&mut reader, source.to_str())
            .map_err(user)?;
        let index = BinaryTableIndex::load(&dir.0.join(SITES_INDEX_FILE_NAME)).map_err(user)?;
        let decimationTable = STRDecimationTable::new(
            dir.0
                .join(DECIMATION_TABLE_FILE_NAME)
                .to_str()
                .ok_or("Invalid STR table path")?,
        )?;
        Ok(Self {
            dir,
            index,
            dictionary,
            decimationTable,
        })
    }
    pub(crate) fn dictionary(&self) -> &SAMSequenceDictionary {
        &self.dictionary
    }
    pub(crate) fn locusReader(&self, interval: &SimpleInterval) -> HtsResult<SitesReader> {
        let idx = self.dictionary.getSequenceIndex(interval.getContig());
        SitesReader::binaryReader(
            &self.dir.0.join(SITES_FILE_NAME),
            &self.index,
            idx,
            interval.getStart(),
            interval.getEnd(),
        )
        .map_err(user)
    }
}
