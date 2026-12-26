//! ReferenceUtils.loadFastaDictionary for native GATKPath inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{reference::ReferenceSequenceFileFactory, SAMSequenceDictionary},
};
use std::fs::File;

pub(crate) fn loadFastaDictionary(raw: &str) -> HtsResult<SAMSequenceDictionary> {
    let path = HtsPath::new(raw).map_err(user)?;
    let file = File::open(path.toPath().map_err(user)?).map_err(|_| {
        Failure(
            3,
            format!(
        "java.lang.RuntimeException: Could not create open input stream for {raw} (as URI {})",
        path.getURIString()
    ),
        )
    })?;
    ReferenceSequenceFileFactory::loadDictionary(file).map_err(user)?
        .filter(|d| !d.getSequences().is_empty())
        .ok_or_else(|| user(format!("Unknown file is malformed: Could not read sequence dictionary from given fasta file {raw}")))
}
