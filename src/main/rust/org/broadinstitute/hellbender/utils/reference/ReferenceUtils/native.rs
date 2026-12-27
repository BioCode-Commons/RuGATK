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

/// The File overload, unlike the GATKPath overload, supplies an absolute path.
pub(crate) fn loadFastaDictionaryFile(file: &std::path::Path) -> HtsResult<SAMSequenceDictionary> {
    let absolute = std::env::current_dir().map_err(user)?.join(file);
    let name = absolute.to_str().ok_or("Invalid UTF-8 dictionary path")?;
    loadFastaDictionary(name).map_err(|mut failure| {
        if failure.0 == 3 && matches!(absolute.try_exists(), Ok(false)) {
            failure.1.push_str(&format!("\nCaused by: java.nio.file.NoSuchFileException: {name}"));
        }
        failure
    })
}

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

/// Keep original IUPAC bytes and uppercase only, like ReferenceDataSource.of(path, true).
/// Feed fixed-size ranges to the same MD5 digest without buffering whole chromosomes.
pub(crate) fn calculateMD5(
    reader: &mut dyn ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile,
    name: &str,
    length: i32,
) -> HtsResult<String> {
    use ruhtsjdk::htsjdk::samtools::util::{Md5CalculatingOutputStream, StringUtil};
    let mut digest = Md5CalculatingOutputStream::new(std::io::sink(), None);
    let error = |e: std::io::Error| Failure(3, format!("java.io.IOException: {e}"));
    let mut next: i64 = 1;
    let length = i64::from(length);
    while next <= length {
        let end = length.min(next + (1 << 20) - 1);
        let mut chunk = reader
            .getSubsequenceAt(name, next, end)
            .map_err(|e| Failure(3, e.toString()))?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let bytes = chunk.getBasesMut();
        if bytes.len() as i64 != end - next + 1 {
            return Err(Failure(
                3,
                format!("Truncated reference {name}:{next}-{end}"),
            ));
        }
        StringUtil::toUpperCaseInPlace(bytes);
        digest.write(bytes).map_err(error)?;
        next = end + 1;
    }
    digest.close().map_err(error)?;
    digest.md5().map(str::to_owned).map_err(error)
}
