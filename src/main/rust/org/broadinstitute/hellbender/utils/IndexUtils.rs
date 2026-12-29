//! Recover contig names when an indexed feature file lacks contig lines.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled, failure::HtsResult, feature_walker::FeatureWalker,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    tribble::index::{tabix::TabixIndex, Index, IndexFactory},
};
use std::path::Path;

pub(crate) fn warnMissingDictionary(uri: &str) {
    if warnEnabled() {
        eprintln!("WARN  IndexUtils - Feature file \"{uri}\" appears to contain no sequence dictionary. Attempting to retrieve a sequence dictionary from the associated index file");
    }
}

pub(crate) fn createSequenceDictionaryFromFeatureIndex(
    path: &Path,
    uri: &str,
) -> HtsResult<Option<SAMSequenceDictionary>> {
    warnMissingDictionary(uri);
    let tribble = format!("{}.idx", path.display());
    if Path::new(&tribble).try_exists().map_err(user)? {
        let index = IndexFactory::loadIndex(&tribble).map_err(user)?;
        if index.isCurrentVersion() {
            return FeatureWalker::indexDictionary(&index).map(Some);
        }
    }
    let tabix = format!("{}.tbi", path.display());
    if Path::new(&tabix).try_exists().map_err(user)? {
        let index = TabixIndex::fromPath(tabix).map_err(user)?;
        if index.isCurrentVersion() {
            return FeatureWalker::indexDictionary(&index).map(Some);
        }
    }
    Ok(None)
}
