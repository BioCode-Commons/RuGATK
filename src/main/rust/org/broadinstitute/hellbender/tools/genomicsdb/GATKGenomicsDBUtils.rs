//! GATKGenomicsDBUtils.createExportConfiguration for local Rust queries.
#![allow(non_snake_case)]

pub use crate::genomicsdb_feature_reader::GenomicsDBFeatureReader;
use crate::genomicsdb_options::GenomicsDBOptions;
use rugatk_genomicsdb::genomicsdb::query_variants::ExportConfiguration;
use std::{io, path::Path};

/// Pass typed export options directly to the local Rust query processor.
pub fn createExportConfiguration(
    workspace: &Path,
    array_name: &str,
    options: GenomicsDBOptions<'_>,
) -> io::Result<ExportConfiguration> {
    let reference = options.reference.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "GenomicsDB requires a reference",
        )
    })?;
    Ok(ExportConfiguration {
        workspace: std::path::absolute(workspace)?,
        array_name: array_name.to_owned(),
        reference: std::path::absolute(reference)?,
        max_alt: options.args.maxDiploidAltAllelesThatCanBeGenotyped as u32 as usize,
        max_genotypes: options.maxGenotypeCount as u32 as usize,
    })
}
