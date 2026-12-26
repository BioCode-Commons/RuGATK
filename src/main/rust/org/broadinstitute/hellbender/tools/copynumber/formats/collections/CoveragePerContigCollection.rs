#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_metadata::{Metadata, Type},
    coverage_per_contig::CoveragePerContig,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    simple_locatable_metadata::SimpleLocatableMetadata,
    variant_walker::native::user,
};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

const SAMPLE_NAME_TABLE_COLUMN: &str = "SAMPLE_NAME";

#[derive(Clone, Debug, PartialEq)]
pub struct CoveragePerContigCollection {
    metadata: SimpleLocatableMetadata,
    records: Vec<CoveragePerContig>,
    contigs: Vec<String>,
}

impl CoveragePerContigCollection {
    pub fn new(
        metadata: &impl LocatableMetadata,
        records: Vec<CoveragePerContig>,
        contigs: Vec<String>,
    ) -> HtsResult<Self> {
        let mut seen = HashSet::from([SAMPLE_NAME_TABLE_COLUMN]);
        if contigs.iter().any(|s| !seen.insert(s.as_str())) {
            return Err(illegalArgument("Cannot have duplicate contigs."));
        }
        Ok(Self {
            metadata: SimpleLocatableMetadata::fromMetadata(metadata),
            records,
            contigs,
        })
    }

    pub fn getMetadata(&self) -> &SimpleLocatableMetadata {
        &self.metadata
    }
    pub fn getMetadataType(&self) -> Type {
        Type::LOCATABLE
    }
    pub fn getRecords(&self) -> &[CoveragePerContig] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }

    pub fn write(&self, file: &Path) -> HtsResult<()> {
        let mut output = BufWriter::new(File::create(file).map_err(user)?);
        output
            .write_all(self.metadata.toHeader().getSAMString().as_bytes())
            .map_err(user)?;
        write!(output, "{SAMPLE_NAME_TABLE_COLUMN}").map_err(user)?;
        for contig in &self.contigs {
            write!(output, "\t{contig}").map_err(user)?;
        }
        writeln!(output).map_err(user)?;
        for sample in &self.records {
            write!(output, "{}", sample.getSampleName()).map_err(user)?;
            for contig in &self.contigs {
                write!(output, "\t{}", sample.getCoverage(contig)?).map_err(user)?;
            }
            writeln!(output).map_err(user)?;
        }
        output.flush().map_err(user)
    }
}
